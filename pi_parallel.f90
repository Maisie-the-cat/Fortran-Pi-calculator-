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
    ! correct for LP64 builds where mp_size_t is int and unsigned
    ! long is 64-bit. The *_ui arguments below are C unsigned long,
    ! passed as signed c_long bit patterns; all values used fit in
    ! signed 64-bit, so this is exact on LP64 and not portable to
    ! LLP64 (Windows), where unsigned long is 32-bit.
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
            import :: mpz_t, c_long
            type(mpz_t), intent(inout) :: rop
            integer(c_long), intent(in), value :: op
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
            import :: mpz_t, c_long
            type(mpz_t), intent(inout) :: rop
            type(mpz_t), intent(in) :: op1
            integer(c_long), intent(in), value :: op2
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
            import :: mpz_t, c_long
            type(mpz_t), intent(inout) :: rop
            integer(c_long), intent(in), value :: base, exp
        end subroutine
        ! Returns the remainder (mp_limb_t, C unsigned long).
        function mpz_tdiv_q_ui(q, n, d) bind(c, name='__gmpz_tdiv_q_ui') &
                result(rem)
            import :: mpz_t, c_long
            type(mpz_t), intent(inout) :: q
            type(mpz_t), intent(in) :: n
            integer(c_long), intent(in), value :: d
            integer(c_long) :: rem
        end function
        subroutine mpz_addmul(rop, op1, op2) bind(c, name='__gmpz_addmul')
            import :: mpz_t
            type(mpz_t), intent(inout) :: rop
            type(mpz_t), intent(in) :: op1, op2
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

module posix_io
    use, intrinsic :: iso_c_binding
    implicit none
    ! Linux/POSIX flags: O_WRONLY|O_CREAT|O_EXCL
    integer(c_int), parameter :: OPEN_FLAGS = 193_c_int
    interface
        function c_open(path, flags, mode) bind(c, name='open') result(fd)
            import :: c_ptr, c_int
            type(c_ptr), intent(in), value :: path
            integer(c_int), intent(in), value :: flags, mode
            integer(c_int) :: fd
        end function
        function c_write(fd, buf, count) bind(c, name='write') result(n)
            import :: c_ptr, c_int, c_size_t, c_long
            integer(c_int), intent(in), value :: fd
            type(c_ptr), intent(in), value :: buf
            integer(c_size_t), intent(in), value :: count
            integer(c_long) :: n
        end function
        function c_close(fd) bind(c, name='close') result(rc)
            import :: c_int
            integer(c_int), intent(in), value :: fd
            integer(c_int) :: rc
        end function
        function c_rename(old, new) bind(c, name='rename') result(rc)
            import :: c_ptr, c_int
            type(c_ptr), intent(in), value :: old, new
            integer(c_int) :: rc
        end function
        function c_unlink(path) bind(c, name='unlink') result(rc)
            import :: c_ptr, c_int
            type(c_ptr), intent(in), value :: path
            integer(c_int) :: rc
        end function
        function c_getpid() bind(c, name='getpid') result(pid)
            import :: c_int
            integer(c_int) :: pid
        end function
    end interface
end module posix_io

module chudnovsky
    use gmp_iface
    use, intrinsic :: iso_c_binding, only: c_long, c_int64_t
    implicit none
    private
    public :: binary_split, task_cutoff, max_task_depth, merge_task_depth

    integer(c_int64_t), parameter :: CHD_A = 13591409_c_int64_t
    integer(c_int64_t), parameter :: CHD_B = 545140134_c_int64_t
    ! 640320**3 / 24
    integer(c_int64_t), parameter :: C3_OVER_24 = 10939058860032000_c_int64_t

    ! Ranges of at most this many terms are evaluated without
    ! spawning OpenMP tasks; tasks are also limited in depth so the
    ! tree does not create far more tasks than threads.
    integer(c_int64_t) :: task_cutoff = 32_c_int64_t
    integer :: max_task_depth = 0
    ! Merge multiplications spawn tasks only at depths below this
    ! (near the root, where operands are large); deeper merges run
    ! sequentially to avoid oversubscription and extra workspace.
    integer :: merge_task_depth = 2

contains

    ! Binary splitting over terms [a, b). On return P, Q, T are
    ! initialised and owned by the caller, who must mpz_clear them.
    ! With S = T/Q the partial Chudnovsky sum, pi is
    ! 426880*sqrt(10005)*Q/T (the a=0 term, A, is included in T).
    recursive subroutine binary_split(a, b, depth, p, q, t)
        integer(c_int64_t), intent(in) :: a, b
        integer, intent(in) :: depth
        type(mpz_t), intent(inout) :: p, q, t
        type(mpz_t) :: p1, q1, t1, p2, q2, t2, tmp1
        logical :: merge_spawn
        integer(c_int64_t) :: m
        logical :: spawn

        if (b - a == 1_c_int64_t) then
            call mpz_init(p)
            call mpz_init(q)
            call mpz_init(t)
            if (a == 0_c_int64_t) then
                call mpz_set_ui(p, 1_c_long)
                call mpz_set_ui(q, 1_c_long)
                call mpz_set_si(t, int(CHD_A, c_long))
            else
                ! P = (6a-5)(2a-1)(6a-1); batch factors in int64
                ! while the product cannot overflow (a < 200000).
                if (a < 200000_c_int64_t) then
                    call mpz_set_si(p, int((6_c_int64_t*a - 5_c_int64_t) * &
                        (2_c_int64_t*a - 1_c_int64_t) * &
                        (6_c_int64_t*a - 1_c_int64_t), c_long))
                else
                    call mpz_set_si(p, int(6_c_int64_t*a - 5_c_int64_t, c_long))
                    call mpz_mul_si(p, p, int(2_c_int64_t*a - 1_c_int64_t, c_long))
                    call mpz_mul_si(p, p, int(6_c_int64_t*a - 1_c_int64_t, c_long))
                end if
                ! Q = a^3 * 640320^3 / 24; a^3 fits int64 for a < 2e6.
                if (a < 2000000_c_int64_t) then
                    call mpz_set_si(q, int(a*a*a, c_long))
                else
                    call mpz_set_si(q, int(a, c_long))
                    call mpz_mul_si(q, q, int(a, c_long))
                    call mpz_mul_si(q, q, int(a, c_long))
                end if
                call mpz_mul_ui(q, q, int(C3_OVER_24, c_long))
                ! T = P * (A + B*a), negated for odd a
                call mpz_mul_si(t, p, int(CHD_A + CHD_B*a, c_long))
                if (mod(a, 2_c_int64_t) == 1_c_int64_t) call mpz_neg(t, t)
            end if
            return
        end if

        ! Weighted split: right terms have larger operands, so give
        ! the left subtree slightly more terms to balance work.
        if (depth < 2) then
            m = a + max(1_c_int64_t, (b - a) * 45_c_int64_t / 100_c_int64_t)
        else
            m = a + max(1_c_int64_t, (b - a) / 2_c_int64_t)
        end if
        if (m >= b) m = b - 1_c_int64_t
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
        ! T = Q2*T1 + P1*T2 ; P = P1*P2 ; Q = Q1*Q2. The four
        ! multiplications are independent; near the root they are
        ! the serial bottleneck, so spawn them as tasks when large.
        merge_spawn = spawn .and. (depth < merge_task_depth)
        if (merge_spawn) then
            !$omp task shared(t, q2, t1)
            call mpz_mul(t, q2, t1)
            !$omp end task
            !$omp task shared(tmp1, p1, t2)
            call mpz_mul(tmp1, p1, t2)
            !$omp end task
            !$omp task shared(p, p1, p2)
            call mpz_mul(p, p1, p2)
            !$omp end task
            !$omp task shared(q, q1, q2)
            call mpz_mul(q, q1, q2)
            !$omp end task
            !$omp taskwait
            call mpz_add(t, t, tmp1)
        else
            call mpz_mul(t, q2, t1)
            call mpz_clear(t1)
            call mpz_addmul(t, p1, t2)
            call mpz_clear(t2)
            call mpz_mul(p, p1, p2)
            call mpz_clear(p1)
            call mpz_clear(p2)
            call mpz_mul(q, q1, q2)
            call mpz_clear(q1)
            call mpz_clear(q2)
            call mpz_clear(tmp1)
            return
        end if
        call mpz_clear(tmp1)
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
    use posix_io
    use, intrinsic :: iso_c_binding
    use, intrinsic :: iso_fortran_env, only: int64, error_unit, output_unit
    use omp_lib
    implicit none

    integer(int64), parameter :: GUARD = 50_int64
    integer(int64), parameter :: DEFAULT_DIGITS = 10000_int64
    ! Conservative peak-memory estimate per requested digit, covering
    ! the P/Q/T tree, merge temporaries, the square root, the final
    ! division and decimal conversion. Used only for the RAM cap.
    integer(int64), parameter :: BYTES_PER_DIGIT = 40_int64
    real(8), parameter :: DIGITS_PER_TERM = 14.181647462725477d0

    integer(int64) :: digits, terms, cap
    integer :: threads, i, nargs, ios
    integer(int64) :: threads64
    logical :: force, quiet, overwrite, seen_digits, seen_output, seen_threads
    logical :: seen_force, seen_quiet, seen_overwrite
    character(len=1024) :: arg, output_file, temp_file
    integer(c_int) :: out_fd
    logical :: to_file, file_exists
    type(mpz_t) :: p, q, t, sqrt_val, tmp, scaled
    integer(c_size_t) :: nchars
    character(kind=c_char), allocatable, target :: buf(:)
    integer(int64) :: result_len, guard_left
    integer(c_long) :: rem
    real(8) :: t_start, t_split, t_final, t_conv, t_out

    digits = DEFAULT_DIGITS
    threads = 0
    force = .false.
    quiet = .false.
    overwrite = .false.
    seen_digits = .false.
    seen_output = .false.
    seen_threads = .false.
    seen_force = .false.
    seen_quiet = .false.
    seen_overwrite = .false.
    output_file = ''
    temp_file = ''
    out_fd = 1_c_int
    to_file = .false.

    nargs = command_argument_count()
    i = 1
    do while (i <= nargs)
        call get_arg(i, arg)
        select case (trim(arg))
        case ('--help', '-h')
            call print_usage(output_unit)
            stop
        case ('--force')
            if (seen_force) call die('--force given more than once')
            seen_force = .true.
            force = .true.
        case ('--quiet')
            if (seen_quiet) call die('--quiet given more than once')
            seen_quiet = .true.
            quiet = .true.
        case ('--overwrite')
            if (seen_overwrite) call die('--overwrite given more than once')
            seen_overwrite = .true.
            overwrite = .true.
        case ('--output', '-o')
            if (seen_output) call die('--output given more than once')
            seen_output = .true.
            i = i + 1
            if (i > nargs) call die('--output needs a file name')
            call get_arg(i, output_file)
            if (len_trim(output_file) == 0) &
                call die('--output needs a non-empty file name')
        case ('--threads')
            if (seen_threads) call die('--threads given more than once')
            seen_threads = .true.
            i = i + 1
            if (i > nargs) call die('--threads needs a count')
            call get_arg(i, arg)
            threads64 = parse_uint(arg, '--threads')
            if (threads64 < 1_int64 .or. threads64 > 1024_int64) &
                call die('--threads must be between 1 and 1024')
            threads = int(threads64)
        case default
            if (arg(1:1) == '-') call die('unknown option: ' // trim(arg))
            if (seen_digits) call die('digit count given more than once')
            seen_digits = .true.
            digits = parse_uint(arg, 'digit count')
        end select
        i = i + 1
    end do

    if (digits < 1_int64) call die('digit count must be at least 1')
    if (digits > 1000000000_int64) &
        call die('digit count above 1,000,000,000 is not supported')

    if (threads > 0) call omp_set_num_threads(threads)
    threads = omp_get_max_threads()
    if (threads > 1024) then
        if (.not. quiet) write(error_unit, '(A,I0,A)') &
            'warning: thread count ', threads, ' capped at 1024'
        threads = 1024
        call omp_set_num_threads(threads)
    end if
    if (threads < 1) threads = 1

    ! RAM-aware cap: refuse digit counts estimated to need more than
    ! 40% of currently available memory, unless --force is given.
    cap = ram_digit_cap(digits, threads)
    if (cap < 0_int64 .and. .not. quiet) then
        write(error_unit, '(A)') 'warning: /proc/meminfo unavailable; ' // &
            'RAM-aware cap not applied'
    end if
    if (cap > 0_int64 .and. digits > cap .and. .not. force) then
        write(error_unit, '(A,I0,A,I0,A)') &
            'error: ', digits, ' digits exceeds the RAM-aware cap of ', &
            cap, ' digits (40% of available memory). ' // &
            'Re-run with --force to override.'
        stop 1
    end if

    ! Open a temporary file beside the target before computing so an
    ! unwritable path fails fast; rename over the target only on
    ! success, so a failed run never destroys an existing result.
    if (seen_output) then
        to_file = .true.
        inquire(file=trim(output_file), exist=file_exists)
        if (file_exists .and. .not. overwrite) &
            call die('output file exists (use --overwrite): ' // &
                     trim(output_file))
        call open_temp_output()
    end if

    terms = int((digits + GUARD) / DIGITS_PER_TERM, int64) + 2_int64
    if (digits < 50000_int64) then
        ! Below this size task overhead exceeds the gain (measured:
        ! 4 threads slower than serial at 100,000 digits before the
        ! merge-task threshold; splitting alone is serial here).
        max_task_depth = 0
        threads = 1
        call omp_set_num_threads(1)
    else
        max_task_depth = 0
        do while (max_task_depth < 30 .and. &
                  2_int64**max_task_depth < int(threads, int64))
            max_task_depth = max_task_depth + 1
        end do
        max_task_depth = max_task_depth + 2
    end if
    ! Grain size scales with problem size: aim for several leaf
    ! tasks per thread without tiny-task overhead.
    task_cutoff = max(16_int64, min(512_int64, &
                      terms / max(1_int64, int(threads, int64) * 8_int64)))

    t_start = omp_get_wtime()
    !$omp parallel
    !$omp single
    call binary_split(0_int64, terms, 0, p, q, t)
    !$omp end single
    !$omp end parallel
    t_split = omp_get_wtime()
    call mpz_clear(p)  ! only Q and T are needed from here

    ! sqrt_val = floor(sqrt(10005) * 10^(digits+GUARD))
    call mpz_init(sqrt_val)
    call mpz_init(tmp)
    call mpz_init(scaled)
    call mpz_ui_pow_ui(tmp, 10_c_long, &
                       int(2_int64*(digits + GUARD), c_long))
    call mpz_mul_ui(tmp, tmp, 10005_c_long)
    call mpz_sqrt(sqrt_val, tmp)
    call mpz_clear(tmp)
    ! scaled = floor(pi * 10^(digits+GUARD)) = 426880*sqrt_val*Q / T
    call mpz_mul(scaled, q, sqrt_val)
    call mpz_clear(q)
    call mpz_clear(sqrt_val)
    call mpz_mul_ui(scaled, scaled, 426880_c_long)
    call mpz_tdiv_q(scaled, scaled, t)
    call mpz_clear(t)
    ! Drop the guard digits by truncation. 50 guard digits make a
    ! last-digit error practically impossible (it would need a run
    ! of ~50 9s/0s in pi at the truncation point); this is standard
    ! practice, not a proof at arbitrary sizes.
    guard_left = GUARD
    do while (guard_left >= 10_int64)
        rem = mpz_tdiv_q_ui(scaled, scaled, 10000000000_c_long)
        guard_left = guard_left - 10_int64
    end do
    if (guard_left > 0_int64) &
        rem = mpz_tdiv_q_ui(scaled, scaled, &
                            int(10_int64**guard_left, c_long))
    t_final = omp_get_wtime()

    nchars = mpz_sizeinbase(scaled, 10_c_int)
    allocate(buf(nchars + 2_c_size_t), stat=ios)
    if (ios /= 0) call die('allocation failed for decimal conversion')
    if (.not. c_associated(mpz_get_str(c_loc(buf), 10_c_int, scaled))) &
        call die('decimal conversion failed')
    call mpz_clear(scaled)
    result_len = 0_int64
    do while (buf(result_len + 1) /= c_null_char)
        result_len = result_len + 1_int64
    end do
    t_conv = omp_get_wtime()

    if (result_len /= digits + 1_int64 .or. buf(1) /= '3') then
        call die('internal error: bad result length')
    end if

    ! Write directly from the C buffer: "3." then digits 2..end,
    ! then a newline. Partial writes are looped over; any error
    ! (full disk, broken pipe) is fatal and removes the temp file.
    call write_all(out_fd, '3.')
    call write_buf(out_fd, buf, 2_int64, digits + 1_int64)
    call write_all(out_fd, char(10))
    deallocate(buf)
    if (to_file) then
        if (c_close(out_fd) /= 0_c_int) call die('failed closing output')
        out_fd = -1_c_int
        if (c_rename(c_str(temp_file), c_str(output_file)) /= 0_c_int) &
            call die('failed renaming output into place')
        temp_file = ''
    end if
    t_out = omp_get_wtime()

    if (.not. quiet) then
        write(error_unit, '(A,I0,A,I0,A,I0,A)') 'digits=', digits, &
            ' terms=', terms, ' threads=', threads, ''
        write(error_unit, '(A,F0.3,A)') 'binary splitting: ', &
            t_split - t_start, ' s'
        write(error_unit, '(A,F0.3,A)') 'sqrt + final division: ', &
            t_final - t_split, ' s'
        write(error_unit, '(A,F0.3,A)') 'decimal conversion: ', &
            t_conv - t_final, ' s'
        write(error_unit, '(A,F0.3,A)') 'output: ', t_out - t_conv, ' s'
        write(error_unit, '(A,F0.3,A)') 'total: ', t_out - t_start, ' s'
    end if

contains

    function c_str(text) result(ptr)
        character(len=*), intent(in) :: text
        type(c_ptr) :: ptr
        ! Two rotating buffers so rename(c_str(a), c_str(b)) works.
        character(kind=c_char), allocatable, target, save :: storage(:, :)
        integer, save :: slot = 0
        integer :: j, n
        n = len_trim(text)
        slot = mod(slot, 2) + 1
        if (allocated(storage)) then
            if (size(storage, 1) < n + 1) deallocate(storage)
        end if
        if (.not. allocated(storage)) allocate(storage(max(n + 1, 2048), 2))
        do j = 1, n
            storage(j, slot) = text(j:j)
        end do
        storage(n + 1, slot) = c_null_char
        ptr = c_loc(storage(1, slot))
    end function c_str

    subroutine open_temp_output()
        integer :: attempt
        character(len=32) :: suffix
        do attempt = 0, 99
            if (attempt == 0) then
                write(suffix, '(A,I0)') '.partial.', int(c_getpid())
            else
                write(suffix, '(A,I0,A,I0)') '.partial.', &
                    int(c_getpid()), '.', attempt
            end if
            if (len_trim(output_file) + len_trim(suffix) > &
                len(temp_file)) call die('output file name too long')
            temp_file = trim(output_file) // trim(suffix)
            out_fd = c_open(c_str(temp_file), OPEN_FLAGS, 420_c_int)
            if (out_fd >= 0_c_int) return
        end do
        temp_file = ''
        call die('cannot open output file: ' // trim(output_file))
    end subroutine open_temp_output

    subroutine write_all(fd, text)
        integer(c_int), intent(in) :: fd
        character(len=*), intent(in) :: text
        character(kind=c_char), allocatable, target :: bytes(:)
        integer :: j
        allocate(bytes(len(text)))
        do j = 1, len(text)
            bytes(j) = text(j:j)
        end do
        call write_bytes(fd, c_loc(bytes), int(len(text), int64))
        deallocate(bytes)
    end subroutine write_all

    subroutine write_buf(fd, buffer, first, last)
        integer(c_int), intent(in) :: fd
        character(kind=c_char), target, intent(in) :: buffer(:)
        integer(int64), intent(in) :: first, last
        call write_bytes(fd, c_loc(buffer(first)), last - first + 1_int64)
    end subroutine write_buf

    subroutine write_bytes(fd, ptr, count)
        integer(c_int), intent(in) :: fd
        type(c_ptr), intent(in), value :: ptr
        integer(int64), intent(in) :: count
        integer(int64) :: done, n
        type(c_ptr) :: cur
        integer(c_intptr_t) :: addr
        done = 0_int64
        do while (done < count)
            addr = transfer(ptr, addr) + int(done, c_intptr_t)
            cur = transfer(addr, cur)
            n = int(c_write(fd, cur, int(count - done, c_size_t)), int64)
            if (n <= 0_int64) call die('failed writing output')
            done = done + n
        end do
    end subroutine write_bytes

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
        write(unit, '(A)') '  --overwrite             replace existing output file'
        write(unit, '(A)') '  --quiet                 suppress timings'
        write(unit, '(A)') '  --help, -h              this text'
        write(unit, '(A)') ''
        write(unit, '(A)') 'Digits go to stdout unless --output is ' // &
            'given; timings go to stderr.'
    end subroutine print_usage

    subroutine die(message)
        character(len=*), intent(in) :: message
        integer(c_int) :: rc
        write(error_unit, '(A)') 'error: ' // message
        if (to_file .and. len_trim(temp_file) > 0) then
            if (out_fd >= 0_c_int) rc = c_close(out_fd)
            rc = c_unlink(c_str(temp_file))
        end if
        stop 1
    end subroutine die

    subroutine get_arg(idx, value)
        integer, intent(in) :: idx
        character(len=*), intent(out) :: value
        integer :: arg_len, arg_stat
        call get_command_argument(idx, value, length=arg_len, &
                                  status=arg_stat)
        if (arg_stat /= 0 .or. arg_len > len(value)) &
            call die('argument too long')
    end subroutine get_arg

    ! Strict unsigned decimal: digits only, no sign/comma/spaces.
    function parse_uint(text, what) result(val)
        character(len=*), intent(in) :: text, what
        integer(int64) :: val
        integer :: j, n
        n = len_trim(text)
        if (n == 0) call die('invalid ' // what // ': (empty)')
        val = 0_int64
        do j = 1, n
            if (text(j:j) < '0' .or. text(j:j) > '9') &
                call die('invalid ' // what // ': ' // trim(text))
            if (val > 922337203685477579_int64) &
                call die(what // ' too large: ' // trim(text))
            val = val * 10_int64 + int(iachar(text(j:j)) - iachar('0'), int64)
        end do
    end function parse_uint

    ! Digit cap from MemAvailable in /proc/meminfo: 40% of available
    ! memory at BYTES_PER_DIGIT. Returns 0 when it cannot be read
    ! (returns -1; caller warns, no cap applied).
    function ram_digit_cap(requested, nthreads) result(cap_digits)
        integer(int64), intent(in) :: requested
        integer, intent(in) :: nthreads
        integer(int64) :: cap_digits
        integer :: unit, ios2
        character(len=256) :: line
        integer(int64) :: avail_kb
        cap_digits = -1_int64
        ! PI_PARALLEL_MEMINFO overrides the meminfo path (testing).
        call get_environment_variable('PI_PARALLEL_MEMINFO', line, &
                                      status=ios2)
        if (ios2 /= 0 .or. len_trim(line) == 0) line = '/proc/meminfo'
        open(newunit=unit, file=trim(line), status='old', &
             action='read', iostat=ios2)
        if (ios2 /= 0) return
        do
            read(unit, '(A)', iostat=ios2) line
            if (ios2 /= 0) exit
            if (line(1:13) == 'MemAvailable:') then
                read(line(14:), *, iostat=ios2) avail_kb
                if (ios2 == 0) then
                    ! Bytes/digit grows mildly with size (tree depth,
                    ! conversion workspace); scale the estimate up
                    ! beyond a million digits, capped at 2x.
                    ! Peak memory grows with threads (concurrent
                    ! subtrees, merge workspace): add 4 bytes/digit
                    ! per extra thread, capped at +40.
                    cap_digits = (avail_kb * 1024_int64 * 2_int64 / &
                        5_int64) / (BYTES_PER_DIGIT + &
                        min(40_int64, max(0_int64, &
                        (requested / 1000000_int64) * 4_int64)) + &
                        min(40_int64, &
                        int(max(0, nthreads - 1), int64) * 4_int64))
                end if
                exit
            end if
        end do
        close(unit)
    end function ram_digit_cap

end program pi_parallel
