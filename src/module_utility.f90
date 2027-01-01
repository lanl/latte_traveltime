!
! © 2024-2027. Triad National Security, LLC. All rights reserved.
!
! This program was produced under U.S. Government contract 89233218CNA000001
! for Los Alamos National Laboratory (LANL), which is operated by
! Triad National Security, LLC for the U.S. Department of Energy/National Nuclear
! Security Administration. All rights in the program are reserved by
! Triad National Security, LLC, and the U.S. Department of Energy/National
! Nuclear Security Administration. The Government is granted for itself and
! others acting on its behalf a nonexclusive, paid-up, irrevocable worldwide
! license in this material to reproduce, prepare derivative works,
! distribute copies to the public, perform publicly and display publicly,
! and to permit others to do so.
!
! Author:
!    Kai Gao, kaigao@lanl.gov
!


module utility

    use libflit
    use parameters
    use vars

    implicit none

    private

    public :: divide_shots
    public :: dir_iter_model
    public :: dir_iter_synthetic
    public :: dir_iter_record
    public :: print_misfit
    public :: print_step_info
    public :: make_iter_dir
    public :: traveltime_residual
    public :: compute_shot_misfit
    public :: point_in_domain
    public :: within_the_same_grid
    public :: get_point_value_inside
    public :: traveltime_derivative

contains

    !
    !> Iteration directory of model
    !
    function dir_iter_model(iter) result(dir)

        !> The iteration number
        integer :: iter
        !> The directory to save gradients, search directions, and updated models
        character(len=:), allocatable :: dir
        character(len=1024) :: tmpdir

        tmpdir = tidy(dir_working)//'/iteration_'//num2str(iter)//'/model'

        allocate (character(len=len_trim(tmpdir)) :: dir)
        dir = tidy(tmpdir)

    end function dir_iter_model

    !
    !> Iteration directory of synthetic data
    !
    function dir_iter_synthetic(iter) result(dir)

        !> The iteration number
        integer :: iter
        !> The directory to save synthetic data
        character(len=:), allocatable :: dir
        character(len=1024) :: tmpdir

        if (put_synthetic_in_scratch .and. .not. yn_enforce_update) then
            ! If the forward modeling is for computing misfit only
            ! and the enforce update is turned off, i.e., allowing step size searches
            ! Then put the forward modeling data to scratch/synthetic (a temporary directory)
            tmpdir = tidy(dir_scratch)//'/synthetic'
        else
            ! Otherwise, put the data to current iteration synthetic directory
            tmpdir = tidy(dir_working)//'/iteration_'//num2str(iter)//'/synthetic'
        end if

        allocate (character(len=len_trim(tmpdir)) :: dir)
        dir = tidy(tmpdir)

    end function dir_iter_synthetic

    !
    !> Iteration directory of record data. Here, the directory is same for different iterations,
    !> as there is no operation like source encoding etc.
    !
    function dir_iter_record(iter) result(dir)

        !> The iteration number
        integer :: iter
        !> The directory to save processed observed data
        character(len=:), allocatable :: dir

        integer :: i

        i = iter
        dir = tidy(dir_record)

    end function dir_iter_record

    !
    !> Make necessary directories in each iteration
    !
    subroutine make_iter_dir

        character(len=1024) :: dir_iteration

        dir_iteration = tidy(dir_working)//'/iteration_'//num2str(iter)

        if (rankid == 0) then
            call make_directory(tidy(dir_iteration)//'/synthetic')
            call make_directory(tidy(dir_iteration)//'/model')
        end if

        call mpibarrier

    end subroutine make_iter_dir

    !
    !> Print error info
    !
    subroutine print_misfit

        integer :: i, tmpi, tmpr
        character(len=1) :: nl = char(10)
        real :: misfit0
        integer :: m

        if (resume_from_iter == 1 .and. iter == 0) then

            misfit0 = 0.0

            ! Allocate memory for misfit arrays
            call alloc_array(shot_misfit, [1, ns, 0, niter_max])
            call alloc_array(step_misfit, [1, ns])
            call alloc_array(data_misfit, [0, niter_max + 1])

            ! Create misfit history ascii file if new inversion
            open (33, file=tidy(file_datamisfit), status='replace')
            close (33)

        end if

        if (resume_from_iter > 1 .and. iter == 0) then

            ! Allocate memory for misfit arrays
            call alloc_array(shot_misfit, [1, ns, 0, niter_max])
            call alloc_array(step_misfit, [1, ns])
            call alloc_array(data_misfit, [0, niter_max + 1])

            ! Read existing misfit history if continued inversion
            open (33, file=tidy(file_datamisfit), status='old')
            do i = 0, resume_from_iter - 1
                read (33, *) tmpi, data_misfit(i), tmpr
            end do
            close (33)

            open (33, file=tidy(file_shotmisfit), status='old', access='stream', form='unformatted')
            do i = 0, resume_from_iter - 1
                read (33) shot_misfit(:, i)
            end do
            close (33)

            misfit0 = data_misfit(0)

        end if

        ! Only in rank 0
        if (rankid == 0 .and. iter >= 1) then

            ! Exit when encountering NaN
            if (.not. (data_misfit(iter) <= float_huge) .or. isnan(data_misfit(iter))) then
                call warn(date_time_compact()//' Error: Misfit is NaN. ')
                call mpistop
            end if

            if (iter == 1 .and. misfit0 == 0) then
                misfit0 = data_misfit(0)
                open (33, file=tidy(file_datamisfit), position='append')
                write (33, '(i4,es18.7,es18.7)') 0, misfit0, 1.0
                close (33)
            end if

            ! Misfit information
            call warn(date_time_compact()//' >>>>>>>>>> Data misfit: ' &
                //num2str(data_misfit(iter), '(es18.7)'))
            if (data_misfit(0) == 0) then
                call warn(date_time_compact()//' >>>>>>>>>> Normalized data misfit: ' &
                    //num2str(0.0, '(es18.7)'))
                stop
            else
                call warn(date_time_compact()//' >>>>>>>>>> Normalized data misfit: ' &
                    //num2str(data_misfit(iter)/data_misfit(0), '(es18.7)'))
            end if

            ! Save misfit history to ASCII file
            open (33, file=tidy(file_datamisfit), status='old', form='formatted', access='direct', recl=41)
            write (33, '(i4,es18.7,es18.7,a)', rec=iter + 1) &
                iter, &
                data_misfit(iter), &
                data_misfit(iter)/data_misfit(0), nl
            close (33)

            ! For an inversion that resumes from iter > 1, truncate
            m = count_nonempty_lines(file_datamisfit)
            if (m > iter + 1) then
                open (33, file=tidy(file_datamisfit), status='replace')
                do i = 0, iter
                    write (33, '(i4,es18.7,es18.7,a)') i, data_misfit(i), data_misfit(i)/data_misfit(0)
                end do
                close (33)
            end if

            ! Output shot misfit
            shot_misfit(:, iter) = step_misfit
            call output_array(shot_misfit(:, 0:iter), tidy(file_shotmisfit))

        end if

        step_misfit = 0.0

        call mpibarrier

        if (iter >= 3) then
            if (data_misfit(iter) == data_misfit(iter - 1) .and. data_misfit(iter - 1) == data_misfit(iter - 2)) then

                ! Reduce maximum step size scaling factor
                step_max_scale_factor = step_max_scale_factor/2.0

                if (yn_flat_stop) then
                    ! If flat-stop is required, then stop

                    if (rankid == 0) then
                        call warn(' ')
                        call warn(date_time_compact()//' The inversion has three successive iterations with identical data misfits. ')
                        call warn(date_time_compact()//' Inversion has stopped. Exiting. ')
                        call warn(' ')
                    end if
                    call mpibarrier
                    call mpiend

                else

                    ! Otherwise, when the program arrives here, it means the inversion cannot perform effective misfit reduction
                    ! anymore. Most likely, it is in some local minimum and cannot find an effective gradient.
                    ! In this case, in the next iteration, we allow some relaxation for misfits.
                    trigger_jumpout = .true.

                    if (rankid == 0) then
                        call warn(date_time_compact()//' Misfit relaxation is enabled. ')
                        call warn(date_time_compact()//' From next iteration on, misfit may increase. ')
                    end if

                end if

            end if
        end if

    end subroutine print_misfit

    !
    !> Print step number information
    !
    subroutine print_step_info(step_number, step, data_misfit)

        integer, intent(in) :: step_number
        real, intent(in) :: step, data_misfit

        if (rankid == 0) then
            if (.not. (data_misfit <= float_huge)) then
                call warn(date_time_compact()//' Error: Misfit is NaN. Exiting. ')
                call mpistop
            end if
            call warn(date_time_compact()//' Trial step number: '//num2str(step_number))
            call warn(date_time_compact()//' Trial step size: '//num2str(step, '(es18.7)'))
            call warn(date_time_compact()//' Data misfit: '//num2str(data_misfit, '(es18.7)'))
        end if

    end subroutine print_step_info

    !
    !> Divide shots into different ranks
    !
    subroutine divide_shots

        real, allocatable, dimension(:, :) :: sxyz, rxyz
        type(meta_array2_real), allocatable, dimension(:) :: ttp_real, tts_real, ttp, tts
        integer :: i, j, l, nr
        real, allocatable, dimension(:, :, :) :: t_all
        integer :: nr_max
        integer, allocatable, dimension(:) :: valid_p, valid_s

        ! The number of sources might be >> the number of stations/receivers.
        ! In such a case, using reciprocity theorem, we exchange the source and receivers
        ! to reduce computational cost. The observed data must also be exchanged accordingly.
        !
        ! Also, for source location, because at a source location, a singularity exists,
        ! the sources and stations must be exchanged regardless of # of sources and receivers.
        if (yn_exchange_sr .or. which_program == 'tloc') then

            if (rankid == 0) then
                call warn('')
                call warn(date_time_compact()//' Exchanging source and receivers... ')
            end if

            ! Find unique receivers
            nr = sum(gmtr(:)%nr)
            rxyz = zeros(nr, 3)
            sxyz = zeros(ns, 3)

            l = 0
            do i = 1, ns
                sxyz(i, :) = [gmtr(i)%srcr(1)%x, gmtr(i)%srcr(1)%y, gmtr(i)%srcr(1)%z]
                do j = 1, gmtr(i)%nr
                    rxyz(l + j, :) = [gmtr(i)%recr(j)%x, gmtr(i)%recr(j)%y, gmtr(i)%recr(j)%z]
                end do
                l = l + gmtr(i)%nr
            end do
            rxyz = unique(rxyz, cols=[1, 2, 3])
            nr = size(rxyz, 1)

            allocate (ttp_real(1:ns))
            allocate (tts_real(1:ns))

            !            ! Every process reads all files, which can become expensive if N_s and/or N_r are large
            !            if (which_program == 'eikonal') then
            !                do i = 1, ns
            !                    ttp_real(i)%array = zeros(gmtr(i)%nr, 1)
            !                    tts_real(i)%array = zeros(gmtr(i)%nr, 1)
            !                end do
            !            else
            !                do i = 1, ns
            !                    select case(which_medium)
            !                        case('acoustic-iso', 'acoustic-tti')
            !                            ttp_real(i)%array = load(tidy(dir_record)//'/shot_'//num2str(gmtr(i)%id)//'_traveltime_p.bin', gmtr(i)%nr, 1)
            !                        case('elastic-iso', 'elastic-tti')
            !                            ttp_real(i)%array = load(tidy(dir_record)//'/shot_'//num2str(gmtr(i)%id)//'_traveltime_p.bin', gmtr(i)%nr, 1)
            !                            tts_real(i)%array = load(tidy(dir_record)//'/shot_'//num2str(gmtr(i)%id)//'_traveltime_s.bin', gmtr(i)%nr, 1)
            !                    end select
            !                end do
            !            end if

            ! Every process reads some files, and share
            !$omp parallel do private(i)
            do i = 1, ns
                ttp_real(i)%array = zeros(gmtr(i)%nr, 1)
                tts_real(i)%array = zeros(gmtr(i)%nr, 1)
            end do
            !$omp end parallel do

            if (which_program /= 'eikonal') then

                nr_max = maxval(gmtr(:)%nr)
                t_all = zeros(nr_max, ns, ndata)

                call alloc_array(shot_in_rank, [0, nrank - 1, 1, 2])
                call cut(1, ns, nrank, shot_in_rank)
                !$omp parallel do private(i)
                do i = shot_in_rank(rankid, 1), shot_in_rank(rankid, 2)
                    select case (which_medium)
                        case ('acoustic-iso', 'acoustic-tti')
                            t_all(1:gmtr(i)%nr, i:i, 1) = load(tidy(dir_record)//'/shot_'//num2str(gmtr(i)%id)//'_traveltime_p.bin', gmtr(i)%nr, 1)
                        case ('elastic-iso', 'elastic-tti')
                            t_all(1:gmtr(i)%nr, i:i, 1) = load(tidy(dir_record)//'/shot_'//num2str(gmtr(i)%id)//'_traveltime_p.bin', gmtr(i)%nr, 1)
                            t_all(1:gmtr(i)%nr, i:i, 2) = load(tidy(dir_record)//'/shot_'//num2str(gmtr(i)%id)//'_traveltime_s.bin', gmtr(i)%nr, 1)
                    end select
                end do
                !$omp end parallel do

                call allreduce_array(t_all)

                !$omp parallel do private(i)
                do i = 1, ns
                    select case (which_medium)
                        case ('acoustic-iso', 'acoustic-tti')
                            ttp_real(i)%array = t_all(1:gmtr(i)%nr, i:i, 1)
                        case ('elastic-iso', 'elastic-tti')
                            ttp_real(i)%array = t_all(1:gmtr(i)%nr, i:i, 1)
                            tts_real(i)%array = t_all(1:gmtr(i)%nr, i:i, 2)
                    end select
                end do
                !$omp end parallel do

            end if
            call mpibarrier

            ! Exchange source and receivers
            gmtr_real = gmtr

            deallocate (gmtr)

            allocate (gmtr(1:nr))
            allocate (ttp(1:nr))
            allocate (tts(1:nr))

            valid_p = zeros(nr)
            valid_s = zeros(nr)

            ! For each virtual source (i.e., real receiver)
            call alloc_array(shot_in_rank, [0, nrank - 1, 1, 2])
            call cut(1, nr, nrank, shot_in_rank)
            !            do i = shot_in_rank(rankid, 1), shot_in_rank(rankid, 2)
            do i = 1, nr

                gmtr(i)%ns = 1
                gmtr(i)%nr = ns
                gmtr(i)%id = i

                ! Virtual source location = unique real receiver location
                allocate (gmtr(i)%srcr(1:1))
                gmtr(i)%srcr(1)%x = rxyz(i, 1)
                gmtr(i)%srcr(1)%y = rxyz(i, 2)
                gmtr(i)%srcr(1)%z = rxyz(i, 3)
                gmtr(i)%srcr(1)%amp = 1.0

                allocate (gmtr(i)%recr(1:gmtr(i)%nr))

                ! Not all virtual receivers will have new time, so set initial values to negative values
                select case (which_medium)
                    case ('acoustic-iso', 'acoustic-tti')
                        ttp(i)%array = zeros(gmtr(i)%nr, 1) - 1.0
                    case ('elastic-iso', 'elastic-tti')
                        ttp(i)%array = zeros(gmtr(i)%nr, 1) - 1.0
                        tts(i)%array = zeros(gmtr(i)%nr, 1) - 1.0
                end select

                ! For each virtual receiver (i.e., real source), nr_virtual = ns_real
                do j = 1, gmtr(i)%nr

                    ! Virtual receiver location = real source location
                    gmtr(i)%recr(j)%x = sxyz(j, 1)
                    gmtr(i)%recr(j)%y = sxyz(j, 2)
                    gmtr(i)%recr(j)%z = sxyz(j, 3)
                    gmtr(i)%recr(j)%t0 = gmtr_real(j)%srcr(1)%t0

                    ! Initial virtual receiver weight is set to zero; if a match is found,
                    ! then the weight can become nonzero
                    gmtr(i)%recr(j)%weight = 0.0

                    ! Virtual receiver time
                    select case (which_medium)
                        case ('acoustic-iso', 'acoustic-tti')
                            do l = 1, gmtr_real(j)%nr
                                ! Here all are internal and from copy-paste, so we can safely use ==
                                if (gmtr(i)%srcr(1)%x == gmtr_real(j)%recr(l)%x &
                                        .and. gmtr(i)%srcr(1)%y == gmtr_real(j)%recr(l)%y &
                                        .and. gmtr(i)%srcr(1)%z == gmtr_real(j)%recr(l)%z &
                                        .and. gmtr(i)%recr(j)%x == gmtr_real(j)%srcr(1)%x &
                                        .and. gmtr(i)%recr(j)%y == gmtr_real(j)%srcr(1)%y &
                                        .and. gmtr(i)%recr(j)%z == gmtr_real(j)%srcr(1)%z) then
                                    ttp(i)%array(j, 1) = ttp_real(j)%array(l, 1)
                                    gmtr(i)%recr(j)%weight = gmtr_real(j)%recr(l)%weight
                                    gmtr(i)%recr(j)%aoff = gmtr_real(j)%recr(l)%aoff
                                    cycle
                                end if
                            end do
                        case ('elastic-iso', 'elastic-tti')
                            do l = 1, gmtr_real(j)%nr
                                if (gmtr(i)%srcr(1)%x == gmtr_real(j)%recr(l)%x &
                                        .and. gmtr(i)%srcr(1)%y == gmtr_real(j)%recr(l)%y &
                                        .and. gmtr(i)%srcr(1)%z == gmtr_real(j)%recr(l)%z &
                                        .and. gmtr(i)%recr(j)%x == gmtr_real(j)%srcr(1)%x &
                                        .and. gmtr(i)%recr(j)%y == gmtr_real(j)%srcr(1)%y &
                                        .and. gmtr(i)%recr(j)%z == gmtr_real(j)%srcr(1)%z) then
                                    ttp(i)%array(j, 1) = ttp_real(j)%array(l, 1)
                                    tts(i)%array(j, 1) = tts_real(j)%array(l, 1)
                                    gmtr(i)%recr(j)%weight = gmtr_real(j)%recr(l)%weight
                                    gmtr(i)%recr(j)%aoff = gmtr_real(j)%recr(l)%aoff
                                    cycle
                                end if
                            end do
                    end select

                end do

                ! Save the exchanged data to processed observed data directory -- dir_working/record_processed
                ! To save time and leverage HPC's parallel I/O, here all processes write but only write
                ! the gathers that are in this process
                if (i >= shot_in_rank(rankid, 1) .and. i <= shot_in_rank(rankid, 2) .and. which_program /= 'eikonal') then
                    call make_directory(tidy(dir_working)//'/record_processed')
                    select case (which_medium)
                        case ('acoustic-iso', 'acoustic-tti')
                            valid_p(i) = count(ttp(i)%array >= 0)
                            call output_array(ttp(i)%array, tidy(dir_working)//'/record_processed/shot_'//num2str(i)//'_traveltime_p.bin')
                        case ('elastic-iso', 'elastic-tti')
                            valid_p(i) = count(ttp(i)%array >= 0)
                            valid_s(i) = count(tts(i)%array >= 0)
                            call output_array(ttp(i)%array, tidy(dir_working)//'/record_processed/shot_'//num2str(i)//'_traveltime_p.bin')
                            call output_array(tts(i)%array, tidy(dir_working)//'/record_processed/shot_'//num2str(i)//'_traveltime_s.bin')
                    end select
                end if

            end do

            call mpibarrier

            ! Change obs data directory to record_processed
            dir_record = tidy(dir_working)//'/record_processed'

            ! The # of virtual receivers is ns_real
            nr_virtual = ns

            ! The # of virtual sources is nr_real_unique
            ns = nr

            if (rankid == 0) then
                call warn(date_time_compact()//' Number of virtual sources = '//num2str(ns))
                call warn(date_time_compact()//' Number of virtual stations = '//num2str(nr_virtual))
            end if

            call allreduce_array(valid_p)
            call allreduce_array(valid_s)
            if (rankid == 0) then
                select case (which_medium)
                    case ('acoustic-iso', 'acoustic-tti')
                        call warn(date_time_compact()//' Distribution of number of valid Tp per virtual source: ')
                        call plot_histogram(valid_p*1.0)
                    case ('elastic-iso', 'elastic-tti')
                        call warn(date_time_compact()//' Distribution of number of valid Tp per virtual source: ')
                        call plot_histogram(valid_p*1.0)
                        call warn(date_time_compact()//' Distribution of number of valid Ts per virtual source: ')
                        call plot_histogram(valid_s*1.0)
                end select
            end if

        end if

        ! Divide effective sources into different MPI processess
        if (ns < nrank) then
            if (rankid == 0) then
                call warn(' <divide_shots> Error: # of shots '//num2str(ns)//' < # of MPI ranks '//num2str(nrank))
            end if
            call mpibarrier
            stop
        end if
        call alloc_array(shot_in_rank, [0, nrank - 1, 1, 2])
        call cut(1, ns, nrank, shot_in_rank)

    end subroutine divide_shots

    !
    !> Compute residual traveltime using absolute difference: $$\Delta T_i = T_{\text{syn}, i} - T_{\text{obs}, i}$$
    !> or double difference:
    !> $$\Delta T_i = \sum_{k = 1}^{N_r} w_k [(T_{\text{syn}, i} - T_{\text{syn}, k}) - (T_{\text{obs}, i} - T_{\text{obs}, k})]$$
    !
    subroutine traveltime_residual(tsyn, tobs, weight, tresidual, tmisfit)

        !> Synthetic traveltime, where each column represents a set of traveltime.
        !> For instance, fisrt-arrival, reflector 1, reflector 2, ...
        real, dimension(:, :), intent(in) :: tsyn
        !> Observed traveltime
        real, dimension(:, :), intent(inout) :: tobs
        !> Weight of each datum
        real, dimension(:, :), intent(in) :: weight
        !> Residual traveltime computed using either absolute difference or double difference
        real, allocatable, dimension(:, :), intent(inout) :: tresidual
        !> Misfit
        real, allocatable, dimension(:, :), intent(inout) :: tmisfit

        integer :: nr, nd, i, j, k
        real :: d

        nr = size(tsyn, 1)
        nd = size(tsyn, 2)
        tresidual = zeros_like(tsyn)
        tmisfit = zeros_like(tsyn)

        select case (misfit_type)

            case ('absolute-difference', 'ad')

                !$omp parallel do private(i, j, d)
                do i = 1, nd
                    ! Only compute for nonzero data
                    if (maxval(tsyn(:, i)) > 0 .and. maxval(tobs(:, i)) > 0) then
                        do j = 1, nr
                            ! If a value of field record is negative, then ignore
                            if (tobs(j, i) >= 0) then
                                d = tsyn(j, i) - tobs(j, i)
                                tresidual(j, i) = d
                                tmisfit(j, i) = d**2
                            end if
                        end do
                    end if
                end do
                !$omp end parallel do

            case ('double-difference', 'dd')

                !$omp parallel do private(i, j, k, d)
                do i = 1, nd
                    ! Only compute for nonzero data
                    if (maxval(tsyn(:, i)) > 0 .and. maxval(tobs(:, i)) > 0) then
                        do j = 1, nr
                            ! If a value of field record is negative, then ignore
                            do k = 1, nr
                                if (tobs(j, i) >= 0 .and. tobs(k, i) >= 0) then
                                    d = (tsyn(j, i) - tsyn(k, i)) - (tobs(j, i) - tobs(k, i))
                                    tresidual(j, i) = tresidual(j, i) + weight(k, i)*d
                                    tmisfit(j, i) = tmisfit(j, i) + weight(k, i)*d**2
                                end if
                            end do
                        end do
                    end if
                end do
                !$omp end parallel do

        end select

    end subroutine traveltime_residual

    !
    !> Compute travletime misfit for a gather
    !
    subroutine compute_shot_misfit(ishot, dir_field, label, ttp_syn, ttp_obs, ttp_residual, m, tsyn_all, tobs_all, weight_used)

        !> Source index
        integer, intent(in) :: ishot
        !> Directory of observed traveltime data; for source-receiver-exchanged data, the directory is
        !> dir_working/record_processed
        character(len=*), intent(in) :: dir_field
        !> Data name
        character(len=*), intent(in) :: label
        !> Synthetic traveltime
        real, dimension(:, :), intent(in) :: ttp_syn
        !> Observed traveltime, which is read from file
        real, allocatable, dimension(:, :), intent(inout) :: ttp_obs
        !> Residual traveltime, which is computed by absolute or double difference
        real, allocatable, dimension(:, :), intent(out) :: ttp_residual
        !> Value of traveltime misfit of this source
        real, intent(inout) :: m
        !> Nonzero source initiation time
        real, dimension(:, :), intent(in), optional :: tsyn_all, tobs_all
        !> The weight of each datum in the misfit
        real, allocatable, dimension(:, :), intent(out), optional :: weight_used

        real, allocatable, dimension(:, :) :: weight, ttp_misfit
        integer :: i, j
        real :: d, omin, omax

        ! Weights of the receivers
        weight = spread(gmtr(ishot)%recr(:)%weight, 2, nrefl + 1)

        ! For the reflection data of trtt, zero the weights outside the offset
        ! range in use (reflection_offset_range), which depends on whether the
        ! reflectors are being imaged or refined
        if (which_program == 'trtt') then
            call reflection_offset_range(omin, omax)
            do i = 1, gmtr(ishot)%nr
                if (gmtr(ishot)%recr(i)%aoff < omin .or. gmtr(ishot)%recr(i)%aoff > omax) then
                    weight(i, 2:) = 0
                end if
            end do
        end if

        if (yn_dd_no_st0) then

            call assert(present(tsyn_all) .and. present(tobs_all), ' <compute_shot_misfit> Error: tloc-dd requires all data ')

            ! For now only considers transmission data (no reflection)
            ttp_residual = zeros(gmtr(ishot)%nr, 1)
            ttp_misfit = zeros_like(ttp_residual)
            !$omp parallel do private(i, j, d)
            do j = 1, gmtr(ishot)%nr
                ! The following condition is almost redundant at this moment, because
                ! only transmission data are considered. In case there are reflection data
                ! this is necessary to avoid unnecessary computation.
                if (maxval(tsyn_all(j, :)) > 0 .and. maxval(tobs_all(j, :)) > 0) then
                    !
                    ! Here, in constrast to tloc-ad, the summation should cover all real receivers (virtual sources), which is ns, for
                    ! a specific real source (virtual receiver)
                    !
                    ! In this way,
                    !   tsyn_all(j, ishot) and tsyn_all(j, i) (i = 1, ns) differ only by absolute traveltime (naturally)
                    !   tobs_all(j, ishot) and tobs_all(j, i) (i = 1, ns) differ only by absolute traveltime (t0 removed)
                    !
                    ! As a reference,
                    !   tobs_all(:, ishot) differ by both t0 and absolute traveltime
                    ! thus dd does not apply and must use ad to invert for t0,
                    ! even if in rare cases, t0 are same for all real sources (virtual receivers)
                    !
                    do i = 1, ns
                        ! For observed data, some traces must be negative (i.e., no data). In this case, the
                        ! summation only applies to traces that have data
                        if (tobs_all(j, ishot) >= 0 .and. tobs_all(j, i) >= 0) then
                            d = (tsyn_all(j, ishot) - tsyn_all(j, i)) - (tobs_all(j, ishot) - tobs_all(j, i))
                            ttp_residual(j, 1) = ttp_residual(j, 1) + gmtr(i)%recr(j)%weight*d
                            ttp_misfit(j, 1) = ttp_misfit(j, 1) + gmtr(i)%recr(j)%weight*d**2
                        end if
                    end do
                end if
            end do
            !$omp end parallel do

        else

            ! Read observed data
            ttp_obs = load(tidy(dir_field)//'/shot_'//num2str(gmtr(ishot)%id)//'_traveltime_'//tidy(label)//'.bin', gmtr(ishot)%nr, nrefl + 1)

            ! A receiver in air has zero traveltime, and its pick is not used
            where (ttp_syn == 0 .and. spread(gmtr(ishot)%recr(:)%aoff, 2, nrefl + 1) > 0 .and. which_program /= 'tloc') ttp_obs = -1

            ! A missing pick has zero weight
            where (ttp_obs < 0) weight = 0

            ! Compute traveltime misfit
            call traveltime_residual(ttp_syn, ttp_obs, weight, ttp_residual, ttp_misfit)

        end if

        ! Multiply weights to traces
        !$omp parallel do private(i, j)
        do i = 1, gmtr(ishot)%nr
            do j = 1, size(ttp_residual, 2)

                weight(i, j) = weight(i, j)*misfit_weight(j)

                if (abs(ttp_residual(i, j)) > misfit_threshold) then
                    weight(i, j) = 0
                end if

            end do
        end do
        !$omp end parallel do

        if (present(weight_used)) then
            weight_used = weight
        end if

        ! Compute loss
        m = m + sum(ttp_misfit*weight)

        ! Output
        ttp_residual = ttp_residual*weight

    end subroutine compute_shot_misfit

    !
    !> Derivative of the traveltimes t along a grid line at point i. A neighbor
    !> outside the model or in air (zero traveltime) is not used
    !
    function traveltime_derivative(t, i, d) result(dt)

        real, dimension(:), intent(in) :: t
        integer, intent(in) :: i
        real, intent(in) :: d
        real :: dt

        integer :: i1, i2

        i1 = max(i - 1, 1)
        i2 = min(i + 1, size(t))

        if (t(i1) == 0) then
            i1 = i
        end if 
        if (t(i2) == 0) then
            i2 = i
        end if 

        dt = (t(i2) - t(i1))/(max(i2 - i1, 1)*d)

    end function traveltime_derivative


#ifdef dim2

    !
    ! Check if a point is inside of the model domain
    !
    function point_in_domain(p, n, o, d, v) result(f)

        double precision, dimension(:) :: p, o, d
        integer, dimension(:) :: n
        double precision, dimension(:, :) :: v
        logical :: f

        double precision :: p1, p2
        integer :: n1, n2
        double precision :: d1, d2, o1, o2
        integer, dimension(1:2) :: ii, jj
        integer :: i, j

        f = .true.

        n1 = n(1)
        n2 = n(2)
        d1 = d(1)
        d2 = d(2)
        o1 = o(1)
        o2 = o(2)
        p1 = p(1) - o1
        p2 = p(2) - o2

        if (p1 < 0 .or. p1 > (n1 - 1)*d1 &
                .or. p2 < 0 .or. p2 > (n2 - 1)*d2) then
            f = .false.
            return
        end if

        ii = [floor(p1/d1) + 1, ceiling(p1/d1) + 1]
        jj = [floor(p2/d2) + 1, ceiling(p2/d2) + 1]
        do i = 1, 2
            do j = 1, 2
                if (v(ii(i), jj(j)) == 0) then
                    f = .false.
                    return
                end if
            end do
        end do

    end function point_in_domain

    !
    ! Linear interpolation to get the value of a point inside a grid
    !
    function get_point_value_inside(p, n, o, d, v) result(f)

        double precision, dimension(:) :: p, o, d
        integer, dimension(:) :: n
        double precision, dimension(:, :) :: v
        double precision :: f

        double precision :: p1, p2
        integer :: n1, n2
        double precision :: d1, d2, o1, o2
        integer :: i1beg, i1end
        integer :: i2beg, i2end

        f = .true.

        n1 = n(1)
        n2 = n(2)
        d1 = d(1)
        d2 = d(2)
        o1 = o(1)
        o2 = o(2)
        p1 = p(1) - o1
        p2 = p(2) - o2

        i1beg = floor(p1/d1) + 1
        i1end = ceiling(p1/d1) + 1
        i2beg = floor(p2/d2) + 1
        i2end = ceiling(p2/d2) + 1

        if (i1beg == i1end .and. i2beg == i2end) then

            f = v(i1beg, i2beg)

        else if (i1beg == i1end .and. i2beg /= i2end) then

            f = point_interp_linear( &
                ([i2beg, i2end] - 1)*d2, &
                v(i1beg, i2beg:i2end), &
                p2)

        else if (i1beg /= i1end .and. i2beg == i2end) then

            f = point_interp_linear( &
                ([i1beg, i1end] - 1)*d1, &
                v(i1beg:i1end, i2beg), &
                p1)

        else

            f = point_interp_linear( &
                ([i1beg, i1end] - 1)*d1, &
                ([i2beg, i2end] - 1)*d2, &
                v(i1beg:i1end, i2beg:i2end), &
                p1, p2)

        end if

    end function get_point_value_inside

    !
    ! Check if two points are in the same grid
    !
    function within_the_same_grid(pa, pb, o, d) result(f)

        double precision, dimension(:) :: pa, pb, o, d
        logical :: f

        double precision :: p1_a, p2_a
        double precision :: p1_b, p2_b
        double precision :: d1, d2, o1, o2
        integer :: i1beg_a, i1end_a
        integer :: i2beg_a, i2end_a
        integer :: i1beg_b, i1end_b
        integer :: i2beg_b, i2end_b

        d1 = d(1)
        d2 = d(2)
        o1 = o(1)
        o2 = o(2)
        p1_a = pa(1) - o1
        p2_a = pa(2) - o2
        p1_b = pb(1) - o1
        p2_b = pb(2) - o2

        i1beg_a = floor(p1_a/d1) + 1
        i1end_a = ceiling(p1_a/d1) + 1
        i2beg_a = floor(p2_a/d2) + 1
        i2end_a = ceiling(p2_a/d2) + 1

        i1beg_b = floor(p1_b/d1) + 1
        i1end_b = ceiling(p1_b/d1) + 1
        i2beg_b = floor(p2_b/d2) + 1
        i2end_b = ceiling(p2_b/d2) + 1

        f = i1beg_a == i1beg_b &
            .and. i1end_a == i1end_b &
            .and. i2beg_a == i2beg_b &
            .and. i2end_a == i2end_b

    end function within_the_same_grid

#endif

#ifdef dim3

    !
    ! Check if a point is inside of the model domain
    !
    function point_in_domain(p, n, o, d, v) result(f)

        double precision, dimension(:) :: p, o, d
        integer, dimension(:) :: n
        double precision, dimension(:, :, :) :: v
        logical :: f

        double precision :: p1, p2, p3
        integer :: n1, n2, n3
        double precision :: d1, d2, d3, o1, o2, o3
        integer, dimension(1:2) :: ii, jj, kk
        integer :: i, j, k

        f = .true.

        n1 = n(1)
        n2 = n(2)
        n3 = n(3)
        d1 = d(1)
        d2 = d(2)
        d3 = d(3)
        o1 = o(1)
        o2 = o(2)
        o3 = o(3)
        p1 = p(1) - o1
        p2 = p(2) - o2
        p3 = p(3) - o3

        if (p1 < 0 .or. p1 > (n1 - 1)*d1 &
                .or. p2 < 0 .or. p2 > (n2 - 1)*d2 &
                .or. p3 < 0 .or. p3 > (n3 - 1)*d3) then
            f = .false.
            return
        end if

        ii = [floor(p1/d1) + 1, ceiling(p1/d1) + 1]
        jj = [floor(p2/d2) + 1, ceiling(p2/d2) + 1]
        kk = [floor(p3/d3) + 1, ceiling(p3/d3) + 1]
        do i = 1, 2
            do j = 1, 2
                do k = 1, 2
                    if (v(ii(i), jj(j), kk(k)) == 0) then
                        f = .false.
                        return
                    end if
                end do
            end do
        end do

    end function point_in_domain

    !
    ! Linear interpolation to get the value of a point inside a grid
    !
    function get_point_value_inside(p, n, o, d, v) result(f)

        double precision, dimension(:) :: p, o, d
        integer, dimension(:) :: n
        double precision, dimension(:, :, :) :: v
        double precision :: f

        double precision :: p1, p2, p3
        integer :: n1, n2, n3
        double precision :: d1, d2, d3, o1, o2, o3
        integer :: i1beg, i1end
        integer :: i2beg, i2end
        integer :: i3beg, i3end

        f = .true.

        n1 = n(1)
        n2 = n(2)
        n3 = n(3)
        d1 = d(1)
        d2 = d(2)
        d3 = d(3)
        o1 = o(1)
        o2 = o(2)
        o3 = o(3)
        p1 = p(1) - o1
        p2 = p(2) - o2
        p3 = p(3) - o3

        i1beg = floor(p1/d1) + 1
        i1end = ceiling(p1/d1) + 1
        i2beg = floor(p2/d2) + 1
        i2end = ceiling(p2/d2) + 1
        i3beg = floor(p3/d3) + 1
        i3end = ceiling(p3/d3) + 1

        if (i1beg == i1end .and. i2beg == i2end .and. i3beg == i3end) then

            f = v(i1beg, i2beg, i3beg)

        else if (i1beg == i1end .and. i2beg == i2end .and. i3beg /= i3end) then

            f = point_interp_linear( &
                ([i3beg, i3end] - 1)*d3, &
                v(i1beg, i2beg, i3beg:i3end), &
                p3)

        else if (i1beg == i1end .and. i2beg /= i2end .and. i3beg == i3end) then

            f = point_interp_linear( &
                ([i2beg, i2end] - 1)*d2, &
                v(i1beg, i2beg:i2end, i3beg), &
                p2)

        else if (i1beg /= i1end .and. i2beg == i2end .and. i3beg == i3end) then

            f = point_interp_linear( &
                ([i1beg, i1end] - 1)*d1, &
                v(i1beg:i1end, i2beg, i3beg), &
                p1)

        else if (i1beg == i1end .and. i2beg /= i2end .and. i3beg /= i3end) then

            f = point_interp_linear( &
                ([i2beg, i2end] - 1)*d2, &
                ([i3beg, i3end] - 1)*d3, &
                v(i1beg, i2beg:i2end, i3beg:i3end), &
                p2, p3)

        else if (i1beg /= i1end .and. i2beg == i2end .and. i3beg /= i3end) then

            f = point_interp_linear( &
                ([i1beg, i1end] - 1)*d1, &
                ([i3beg, i3end] - 1)*d3, &
                v(i1beg:i1end, i2beg, i3beg:i3end), &
                p1, p3)

        else if (i1beg /= i1end .and. i2beg /= i2end .and. i3beg == i3end) then

            f = point_interp_linear( &
                ([i1beg, i1end] - 1)*d1, &
                ([i2beg, i2end] - 1)*d2, &
                v(i1beg:i1end, i2beg:i2end, i3beg), &
                p1, p2)

        else

            f = point_interp_linear( &
                ([i1beg, i1end] - 1)*d1, &
                ([i2beg, i2end] - 1)*d2, &
                ([i3beg, i3end] - 1)*d3, &
                v(i1beg:i1end, i2beg:i2end, i3beg:i3end), &
                p1, p2, p3)

        end if

    end function get_point_value_inside

    !
    ! Check if two points are in the same grid
    !
    function within_the_same_grid(pa, pb, o, d) result(f)

        double precision, dimension(:) :: pa, pb, o, d
        logical :: f

        double precision :: p1_a, p2_a, p3_a
        double precision :: p1_b, p2_b, p3_b
        double precision :: d1, d2, d3, o1, o2, o3
        integer :: i1beg_a, i1end_a
        integer :: i2beg_a, i2end_a
        integer :: i3beg_a, i3end_a
        integer :: i1beg_b, i1end_b
        integer :: i2beg_b, i2end_b
        integer :: i3beg_b, i3end_b

        d1 = d(1)
        d2 = d(2)
        d3 = d(3)
        o1 = o(1)
        o2 = o(2)
        o3 = o(3)
        p1_a = pa(1) - o1
        p2_a = pa(2) - o2
        p3_a = pa(3) - o3
        p1_b = pb(1) - o1
        p2_b = pb(2) - o2
        p3_b = pb(3) - o3

        i1beg_a = floor(p1_a/d1) + 1
        i1end_a = ceiling(p1_a/d1) + 1
        i2beg_a = floor(p2_a/d2) + 1
        i2end_a = ceiling(p2_a/d2) + 1
        i3beg_a = floor(p3_a/d3) + 1
        i3end_a = ceiling(p3_a/d3) + 1

        i1beg_b = floor(p1_b/d1) + 1
        i1end_b = ceiling(p1_b/d1) + 1
        i2beg_b = floor(p2_b/d2) + 1
        i2end_b = ceiling(p2_b/d2) + 1
        i3beg_b = floor(p3_b/d3) + 1
        i3end_b = ceiling(p3_b/d3) + 1

        f = i1beg_a == i1beg_b &
            .and. i1end_a == i1end_b &
            .and. i2beg_a == i2beg_b &
            .and. i2end_a == i2end_b &
            .and. i3beg_a == i3beg_b &
            .and. i3end_a == i3end_b

    end function within_the_same_grid

#endif

end module utility
