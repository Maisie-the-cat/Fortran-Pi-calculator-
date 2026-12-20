! SPDX-License-Identifier: GPL-3.0-only
! Copyright (C) 2026 Samuel Thornhill
!
! pi_parallel.f90 -- compute pi to a requested number of decimal
! places with the Chudnovsky algorithm and binary splitting.
! Arbitrary-precision arithmetic is provided by GMP; the binary
! splitting tree is parallelised with OpenMP tasks above a cutoff.
!
! Build:  make            (or: gfortran -O2 -fopenmp -o pi_parallel \
!                              pi_parallel.f90 -lgmp)
! Run:    ./pi_parallel [digits] [--output FILE] [--threads N] [--force]
!
! Digits are written to stdout (or FILE) as "3.1415..."; timings and
! diagnostics go to stderr so stdout stays machine-readable.

module gmp_iface
    use, intrinsic :: iso_c_binding
    implicit none

    ! Mirrors GMP's __mpz_struct on common Linux/Unix ABIs
    ! (int, int, pointer). This layout is not part of GMP's public
    ! Fortran API -- GMP has none -- so it is ABI-dependent; it is
    ! correct for the usual LP64/LLP64 builds where mp_size_t is int.
    type, bind(c) :: mpz_t
        integer(c_int) :: mp_alloc
        integer(c_int) :: mp_size
        type(c_ptr)    :: mp_d
    end type mpz_t

    interface
        subroutine mpz_init(x) bind(c, name='__gmpz_init')
            import :: mpz_t
            type(mpz_t), intent(inout) :: x
        end subroutine
        subroutine mpz_clear(x) bind(c, name='__gmpz_clear')
            import :: mpz_t
            type(mpz_t), intent(inout) :: x
        end subroutine
        subroutine mpz_set_ui(rop, op) bind(c, name='__gmpz_set_ui')
            import :: mpz_t, c_int64_t
            type(mpz_t), intent(inout) :: rop
            integer(c_int64_t), intent(in), value :: op
        end subroutine
        subroutine mpz_set_si(rop, op) bind(c, name='__gmpz_set_si')
            import :: mpz_t, c_long
            type(mpz_t), intent(inout) :: rop
            integer(c_long), intent(in), value :: op
        end subroutine
        subroutine mpz_add(rop, op1, op2) bind(c, name='__gmpz_add')
            import :: mpz_t
            type(mpz_t), intent(inout) :: rop
            type(mpz_t), intent(in) :: op1, op2
        end subroutine
        subroutine mpz_mul(rop, op1, op2) bind(c, name='__gmpz_mul')
            import :: mpz_t
            type(mpz_t), intent(inout) :: rop
            type(mpz_t), intent(in) :: op1, op2
        end subroutine
        subroutine mpz_mul_ui(rop, op1, op2) bind(c, name='__gmpz_mul_ui')
            import :: mpz_t, c_int64_t
            type(mpz_t), intent(inout) :: rop
            type(mpz_t), intent(in) :: op1
            integer(c_int64_t), intent(in), value :: op2
        end subroutine
        subroutine mpz_mul_si(rop, op1, op2) bind(c, name='__gmpz_mul_si')
            import :: mpz_t, c_long
            type(mpz_t), intent(inout) :: rop
            type(mpz_t), intent(in) :: op1
            integer(c_long), intent(in), value :: op2
        end subroutine
        subroutine mpz_neg(rop, op) bind(c, name='__gmpz_neg')
            import :: mpz_t
            type(mpz_t), intent(inout) :: rop
            type(mpz_t), intent(in) :: op
        end subroutine
        subroutine mpz_sqrt(rop, op) bind(c, name='__gmpz_sqrt')
            import :: mpz_t
            type(mpz_t), intent(inout) :: rop
            type(mpz_t), intent(in) :: op
        end subroutine
        subroutine mpz_tdiv_q(q, n, d) bind(c, name='__gmpz_tdiv_q')
            import :: mpz_t
            type(mpz_t), intent(inout) :: q
            type(mpz_t), intent(in) :: n, d
        end subroutine
        subroutine mpz_ui_pow_ui(rop, base, exp) &
                bind(c, name='__gmpz_ui_pow_ui')
            import :: mpz_t, c_int64_t
            type(mpz_t), intent(inout) :: rop
            integer(c_int64_t), intent(in), value :: base, exp
        end subroutine
        function mpz_sizeinbase(op, base) &
                bind(c, name='__gmpz_sizeinbase') result(n)
            import :: mpz_t, c_int, c_size_t
            type(mpz_t), intent(in) :: op
            integer(c_int), intent(in), value :: base
            integer(c_size_t) :: n
        end function
        function mpz_get_str(str, base, op) &
                bind(c, name='__gmpz_get_str') result(ptr)
            import :: mpz_t, c_int, c_ptr
            type(c_ptr), intent(in), value :: str
            integer(c_int), intent(in), value :: base
            type(mpz_t), intent(in) :: op
            type(c_ptr) :: ptr
        end function
    end interface
end module gmp_iface

module chudnovsky
    use gmp_iface
    use, intrinsic :: iso_c_binding, only: c_long, c_int64_t, c_int64_t
    implicit none
    private
    public :: binary_split, task_cutoff, max_task_depth

    integer(c_int64_t), parameter :: CHD_A = 13591409_c_int64_t
    integer(c_int64_t), parameter :: CHD_B = 545140134_c_int64_t
    ! 640320**3 / 24
    integer(c_int64_t), parameter :: C3_OVER_24 = 10939058860032000_c_int64_t

    ! Ranges of at most this many terms are evaluated without
    ! spawning OpenMP tasks; tasks are also limited in depth so the
    ! tree does not create far more tasks than threads.
    integer(c_int64_t) :: task_cutoff = 32_c_int64_t
    integer :: max_task_depth = 0

contains

    ! Binary splitting over terms [a, b). On return P, Q, T are
    ! initialised and owned by the caller, who must mpz_clear them.
    ! With S = T/Q the partial Chudnovsky sum, pi is
    ! 426880*sqrt(10005)*Q/T (the a=0 term, A, is included in T).
    recursive subroutine binary_split(a, b, depth, p, q, t)
        integer(c_int64_t), intent(in) :: a, b
        integer, intent(in) :: depth
        type(mpz_t), intent(inout) :: p, q, t
        type(mpz_t) :: p1, q1, t1, p2, q2, t2, tmp1, tmp2
        integer(c_int64_t) :: m
        logical :: spawn

        if (b - a == 1_c_int64_t) then
            call mpz_init(p)
            call mpz_init(q)
            call mpz_init(t)
            if (a == 0_c_int64_t) then
                call mpz_set_ui(p, 1_c_int64_t)
                call mpz_set_ui(q, 1_c_int64_t)
                call mpz_set_si(t, int(CHD_A, c_long))
            else
                ! P = (6a-5)(2a-1)(6a-1)
                call mpz_set_si(p, int(6_c_int64_t*a - 5_c_int64_t, c_long))
                call mpz_mul_si(p, p, int(2_c_int64_t*a - 1_c_int64_t, c_long))
                call mpz_mul_si(p, p, int(6_c_int64_t*a - 1_c_int64_t, c_long))
                ! Q = a^3 * 640320^3 / 24
                call mpz_set_si(q, int(a, c_long))
                call mpz_mul_si(q, q, int(a, c_long))
                call mpz_mul_si(q, q, int(a, c_long))
                call mpz_mul_ui(q, q, C3_OVER_24)
                ! T = P * (A + B*a), negated for odd a
                call mpz_mul_si(t, p, int(CHD_A + CHD_B*a, c_long))
                if (mod(a, 2_c_int64_t) == 1_c_int64_t) call mpz_neg(t, t)
            end if
            return
        end if

        m = (a + b) / 2_c_int64_t
        spawn = (b - a > task_cutoff) .and. (depth < max_task_depth)
        if (spawn) then
            !$omp task shared(p1, q1, t1) firstprivate(a, m, depth)
            call binary_split(a, m, depth + 1, p1, q1, t1)
            !$omp end task
            !$omp task shared(p2, q2, t2) firstprivate(m, b, depth)
            call binary_split(m, b, depth + 1, p2, q2, t2)
            !$omp end task
            !$omp taskwait
        else
            call binary_split(a, m, depth + 1, p1, q1, t1)
            call binary_split(m, b, depth + 1, p2, q2, t2)
        end if

        call mpz_init(p)
        call mpz_init(q)
        call mpz_init(t)
        call mpz_init(tmp1)
        call mpz_init(tmp2)
        ! T = Q2*T1 + P1*T2 ; P = P1*P2 ; Q = Q1*Q2
        call mpz_mul(tmp1, q2, t1)
        call mpz_mul(tmp2, p1, t2)
        call mpz_add(t, tmp1, tmp2)
        call mpz_mul(p, p1, p2)
        call mpz_mul(q, q1, q2)
        call mpz_clear(tmp1)
        call mpz_clear(tmp2)
        call mpz_clear(p1)
        call mpz_clear(q1)
        call mpz_clear(t1)
        call mpz_clear(p2)
        call mpz_clear(q2)
        call mpz_clear(t2)
    end subroutine binary_split

end module chudnovsky

program pi_parallel
    use gmp_iface
    use chudnovsky
    use, intrinsic :: iso_c_binding
    use, intrinsic :: iso_fortran_env, only: int64, error_unit, output_unit
    use omp_lib
    implicit none

    integer(int64), parameter :: GUARD = 20_int64
    integer(int64), parameter :: DEFAULT_DIGITS = 10000_int64
    ! Conservative peak-memory estimate per requested digit, covering
    ! the P/Q/T tree, merge temporaries, the square root, the final
    ! division and decimal conversion. Used only for the RAM cap.
    integer(int64), parameter :: BYTES_PER_DIGIT = 32_int64
    real(8), parameter :: DIGITS_PER_TERM = 14.181647462725477d0

    integer(int64) :: digits, terms, cap
    integer :: threads, i, nargs, ios, unit_out
    logical :: force, quiet
    character(len=1024) :: arg, output_file
    type(mpz_t) :: p, q, t, sqrt_val, tmp, scaled, pow10
    integer(c_size_t) :: nchars
    character(kind=c_char), allocatable, target :: buf(:)
    character(len=:), allocatable :: digits_str
    real(8) :: t_start, t_split, t_final, t_conv
    integer(int64) :: pos, chunk_end

    digits = DEFAULT_DIGITS
    threads = 0
    force = .false.
    quiet = .false.
    output_file = ''

    nargs = command_argument_count()
    i = 1
    do while (i <= nargs)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--help', '-h')
            call print_usage(output_unit)
            stop
        case ('--force')
            force = .true.
        case ('--quiet')
            quiet = .true.
        case ('--output', '-o')
            i = i + 1
            if (i > nargs) call die('--output needs a file name')
            call get_command_argument(i, output_file)
        case ('--threads')
            i = i + 1
            if (i > nargs) call die('--threads needs a count')
            call get_command_argument(i, arg)
            read(arg, *, iostat=ios) threads
            if (ios /= 0 .or. threads < 1) call die('invalid --threads value')
        case default
            if (arg(1:1) == '-') call die('unknown option: ' // trim(arg))
            read(arg, *, iostat=ios) digits
            if (ios /= 0) call die('invalid digit count: ' // trim(arg))
        end select
        i = i + 1
    end do

    if (digits < 1_int64) call die('digit count must be at least 1')
    if (digits > 1000000000_int64) &
        call die('digit count above 1,000,000,000 is not supported')

    if (threads > 0) call omp_set_num_threads(threads)
    threads = omp_get_max_threads()

    ! RAM-aware cap: refuse digit counts estimated to need more than
    ! 40% of currently available memory, unless --force is given.
    cap = ram_digit_cap()
    if (cap > 0_int64 .and. digits > cap .and. .not. force) then
        write(error_unit, '(A,I0,A,I0,A)') &
            'error: ', digits, ' digits exceeds the RAM-aware cap of ', &
            cap, ' digits (40% of available memory at an estimated ' // &
            '32 bytes/digit). Re-run with --force to override.'
        stop 1
    end if

    terms = int((digits + GUARD) / DIGITS_PER_TERM, int64) + 2_int64
    max_task_depth = 0
    do while (2**max_task_depth < threads)
        max_task_depth = max_task_depth + 1
    end do
    max_task_depth = max_task_depth + 2

    t_start = omp_get_wtime()
    !$omp parallel
    !$omp single
    call binary_split(0_int64, terms, 0, p, q, t)
    !$omp end single
    !$omp end parallel
    t_split = omp_get_wtime()

    ! sqrt_val = floor(sqrt(10005) * 10^(digits+GUARD))
    call mpz_init(sqrt_val)
    call mpz_init(tmp)
    call mpz_init(scaled)
    call mpz_init(pow10)
    call mpz_ui_pow_ui(tmp, 10_c_int64_t, &
                       int(2_int64*(digits + GUARD), c_int64_t))
    call mpz_mul_ui(tmp, tmp, 10005_c_int64_t)
    call mpz_sqrt(sqrt_val, tmp)
    ! scaled = floor(pi * 10^(digits+GUARD)) = 426880*sqrt_val*Q / T
    call mpz_mul(scaled, q, sqrt_val)
    call mpz_mul_ui(scaled, scaled, 426880_c_int64_t)
    call mpz_tdiv_q(scaled, scaled, t)
    ! Drop the guard digits (truncation; the retained digits are the
    ! correctly truncated expansion of pi).
    call mpz_ui_pow_ui(pow10, 10_c_int64_t, int(GUARD, c_int64_t))
    call mpz_tdiv_q(scaled, scaled, pow10)
    t_final = omp_get_wtime()

    call mpz_clear(p)
    call mpz_clear(q)
    call mpz_clear(t)
    call mpz_clear(sqrt_val)
    call mpz_clear(tmp)
    call mpz_clear(pow10)

    nchars = mpz_sizeinbase(scaled, 10_c_int)
    allocate(buf(nchars + 2_c_size_t))
    if (.not. c_associated(mpz_get_str(c_loc(buf), 10_c_int, scaled))) &
        call die('decimal conversion failed')
    call mpz_clear(scaled)
    ! mpz_sizeinbase may overestimate by one; use the actual length.
    i = 0
    do while (buf(i + 1) /= c_null_char)
        i = i + 1
    end do
    allocate(character(len=i) :: digits_str)
    do i = 1, len(digits_str)
        digits_str(i:i) = buf(i)
    end do
    deallocate(buf)
    t_conv = omp_get_wtime()

    if (len(digits_str) /= digits + 1_int64 .or. &
        digits_str(1:1) /= '3') then
        call die('internal error: bad result length')
    end if

    if (len_trim(output_file) > 0) then
        open(newunit=unit_out, file=trim(output_file), status='replace', &
             action='write', iostat=ios)
        if (ios /= 0) call die('cannot open output file: ' // trim(output_file))
    else
        unit_out = output_unit
    end if
    write(unit_out, '(A)', advance='no') '3.'
    pos = 2_int64
    do while (pos <= digits + 1_int64)
        chunk_end = min(pos + 4095_int64, digits + 1_int64)
        write(unit_out, '(A)', advance='no') digits_str(pos:chunk_end)
        pos = chunk_end + 1_int64
    end do
    write(unit_out, '(A)') ''
    if (unit_out /= output_unit) close(unit_out)

    if (.not. quiet) then
        write(error_unit, '(A,I0,A,I0,A,I0,A)') 'digits=', digits, &
            ' terms=', terms, ' threads=', threads, ''
        write(error_unit, '(A,F0.3,A)') 'binary splitting: ', &
            t_split - t_start, ' s'
        write(error_unit, '(A,F0.3,A)') 'sqrt + final division: ', &
            t_final - t_split, ' s'
        write(error_unit, '(A,F0.3,A)') 'decimal conversion: ', &
            t_conv - t_final, ' s'
        write(error_unit, '(A,F0.3,A)') 'total: ', t_conv - t_start, ' s'
    end if

contains

    subroutine print_usage(unit)
        integer, intent(in) :: unit
        write(unit, '(A)') 'Usage: pi_parallel [digits] [options]'
        write(unit, '(A)') ''
        write(unit, '(A)') 'Compute pi to <digits> decimal places ' // &
            '(default 10000) with the Chudnovsky algorithm, binary ' // &
            'splitting, GMP and OpenMP tasks.'
        write(unit, '(A)') ''
        write(unit, '(A)') 'Options:'
        write(unit, '(A)') '  --output FILE, -o FILE  write digits to FILE'
        write(unit, '(A)') '  --threads N             OpenMP thread count'
        write(unit, '(A)') '  --force                 override the ' // &
            'RAM-aware digit cap'
        write(unit, '(A)') '  --quiet                 suppress timings'
        write(unit, '(A)') '  --help, -h              this text'
        write(unit, '(A)') ''
        write(unit, '(A)') 'Digits go to stdout unless --output is ' // &
            'given; timings go to stderr.'
    end subroutine print_usage

    subroutine die(message)
        character(len=*), intent(in) :: message
        write(error_unit, '(A)') 'error: ' // message
        stop 1
    end subroutine die

    ! Digit cap from MemAvailable in /proc/meminfo: 40% of available
    ! memory at BYTES_PER_DIGIT. Returns 0 when it cannot be read
    ! (no cap applied).
    function ram_digit_cap() result(cap_digits)
        integer(int64) :: cap_digits
        integer :: unit, ios2
        character(len=256) :: line
        integer(int64) :: avail_kb
        cap_digits = 0_int64
        open(newunit=unit, file='/proc/meminfo', status='old', &
             action='read', iostat=ios2)
        if (ios2 /= 0) return
        do
            read(unit, '(A)', iostat=ios2) line
            if (ios2 /= 0) exit
            if (line(1:13) == 'MemAvailable:') then
                read(line(14:), *, iostat=ios2) avail_kb
                if (ios2 == 0) cap_digits = &
                    (avail_kb * 1024_int64 * 2_int64 / 5_int64) / &
                    BYTES_PER_DIGIT
                exit
            end if
        end do
        close(unit)
    end function ram_digit_cap

end program pi_parallel
