!================================================================================
!
! Copyright (C) 2020 Institute of Theoretical Astrophysics, University of Oslo.
!
! This file is part of Commander3.
!
! Commander3 is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! Commander3 is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with Commander3. If not, see <https://www.gnu.org/licenses/>.
!
!================================================================================
submodule (comm_tod_spider_mod) comm_tod_SPIDER_smod
contains

  !**************************************************
  !             Constructor
  !**************************************************
  module function constructor_spider(cpar, id, id_abs, info, tod_type) result(c)
    !
    ! Constructor function that gathers all the instrument parameters in a pointer
    ! and constructs the objects
    !
    ! Arguments:
    ! ----------
    ! cpar:     derived type
    !           Object containing parameters from the parameterfile.
    ! id_abs:   integer
    !           The index of the current band within the parameters, related to cpar
    ! info:     map_info structure
    !           Information about the maps for this band, like how the maps are distributed in memory
    ! tod_type: string
    !           Instrument specific tod type
    !
    ! Returns
    ! ----------
    ! constructor: pointer
    !              Pointer that contains all instrument data

    implicit none
    type(comm_params),       intent(in) :: cpar
    integer(i4b),            intent(in) :: id, id_abs
    class(comm_mapinfo),     target     :: info
    character(len=128),      intent(in) :: tod_type
    class(comm_SPIDER_tod),  pointer    :: c

    integer(i4b) :: i, nside_beam, lmax_beam, nmaps_beam, ierr
    logical(lgt) :: pol_beam
    character(len=8)     :: det, det_partner
    character(len=2)     :: row_str, row_partner_str
    integer(i4b)         :: row_int, row_partner_int
    integer(i4b)         :: det_index(1)

    call timer%start(TOD_INIT, id_abs)

    ! Allocate object
    allocate(c)

    ! Set up noise PSD type and priors
    c%freq            = cpar%ds_label(id_abs)
    c%n_xi            = 3
    c%noise_psd_model = 'oof'
    allocate(c%xi_n_P_uni(c%n_xi,2))
    allocate(c%xi_n_nu_fit(c%n_xi,2))
    allocate(c%xi_n_P_rms(c%n_xi))

    c%xi_n_P_rms      = [1.d0, 0.1d0, 0.2d0] ! [sigma0, fknee, alpha], Only the sign matters, the active (Gaussian) prior is disabled
    if (trim(c%freq) == 'SPIDER_150') then
       c%xi_n_nu_fit(1,:) = [2.d0, 10d0]       ! sigma0: white-noise band, above fknee and below Nyquist for a 5x decimated spider (~11.9 Hz)
       c%xi_n_P_uni(1,:)  = [0.01d0, 50.d0]    ! sigma0: Tighten these later
       c%xi_n_nu_fit(2,:) = [0.d0, 1.d0]       ! fknee/alpha fit range; its top is the fknee upper bound, as in Commander4
       c%xi_n_nu_fit(3,:) = [0.d0, 1.d0]       ! fknee/alpha fit range; its top is the fknee upper bound, as in Commander4
       c%xi_n_P_uni(2,:)  = [0.0010d0, 1.d0]   ! fknee
       c%xi_n_P_uni(3,:)  = [-2.8d0, -0.4d0]   ! alpha
    else if (trim(c%freq) == 'SPIDER_90') then
       c%xi_n_nu_fit(1,:) = [2.d0, 10d0]       ! sigma0: white-noise band, above fknee and below Nyquist for a 5x decimated spider (~11.9 Hz)
       c%xi_n_P_uni(1,:)  = [0.01d0, 50.d0]    ! sigma0
       c%xi_n_nu_fit(2,:) = [0.d0, 1.d0]       ! fknee/alpha fit range; its top is the fknee upper bound, as in Commander4
       c%xi_n_nu_fit(3,:) = [0.d0, 1.d0]       ! fknee/alpha fit range; its top is the fknee upper bound, as in Commander4
       c%xi_n_P_uni(2,:)  = [0.002d0, 1.d0]    ! fknee
       c%xi_n_P_uni(3,:)  = [-2.8d0, -0.4d0]   ! alpha
    else
       write(*,*) 'Invalid SPIDER frequency label = ', trim(c%freq)
       stop
    end if

    ! Initialize common parameters
    call c%tod_constructor(cpar, id, id_abs, info, tod_type)

    ! Initialize instrument-specific parameters
    c%samprate_lowres = 1.d0  ! Lowres samprate in Hz
    c%nhorn           = 1
    c%ndiode          = 1
    c%compressed_tod  = .false.
    c%correct_sl      = .false.
    c%correct_orb     = .false. ! orb dipole not used at all. SPIDER doesn't see variations in this due to short flight
    c%orb_4pi_beam    = .false.
    c%symm_flags      = .false.

    ! Gain fluctuation PSD for deltaG (base defaults are LFI's)
    ! SPIDER: ome gain per 10-minute chunk, gains ~1000 raw/K_CMB
    ! These are all guesses:
    c%gain_samprate  = 1.d0 / 600.d0
    c%gain_fknee     = c%gain_samprate
    c%gain_sigma_0   = 5.d0 ! This gets reestimated after the first iter anyways
    c%gain_sigma0_std= abs(c%gain_sigma_0(1) * 0.01) ! 1% variations
    c%gain_fknee_std = abs(c%gain_fknee(1) * 0.01) ! 1% variations

    if (trim(c%freq) == 'SPIDER_150') then
       c%chisq_threshold = 100.d0 !20.d0 ! 9.d0
    else if (trim(c%freq) == 'SPIDER_90') then
       c%chisq_threshold = 20.d0 !20.d0 ! 9.d0
    end if

    c%nmaps           = info%nmaps
    !   c%ndet            = num_tokens(trim(adjustl(cpar%ds_tod_dets(id_abs))), ",")
    nside_beam        = 512
    nmaps_beam        = 3
    pol_beam          = .true.
    c%nside_beam      = nside_beam

    ! Get detector labels
    if (index(cpar%ds_tod_dets(id_abs), '.txt') /= 0) then
       call get_detectors(trim(cpar%ds_tod_dets(id_abs)), c%label)
    else
       call get_tokens(trim(adjustl(cpar%ds_tod_dets(id_abs))), ",", c%label)
    end if

    ! Define detector partners for SPIDER mux layout
    ! A/B - pairs are located in alternating rows. E.g., x1r01c09 and x1r02c09 are a pair.
    do i = 1, c%ndet
       det = c%label(i)
       row_str = det(4:5)
       read(row_str, *) row_int
       if (mod(row_int,2)==0) then
          row_partner_int = row_int - 1
       else
          row_partner_int = row_int + 1
       end if
       call int2string(row_partner_int, row_partner_str)
       det_partner = det
       det_partner(4:5) = row_partner_str

       det_index = findloc(c%label, det_partner)
       ! If there is no partner, assign it the index of the partnerless detector itself
       if (det_index(1)==0) then
          det_index(1) = i
       end if
       c%partner(i) = det_index(1)
    end do

    ! Read the actual TOD
    call c%read_tod(c%label, cpar%datadir)

    ! Initialize bandpass mean and proposal matrix
    call c%initialize_bp_covar(cpar%ds_tod_bp_init(id_abs))

    ! Construct lookup tables
    c%pixcache => comm_tod_pixcache(c%nside, c%nside_beam, c%nmaps, .false.)
    call c%precompute_lookups()

    ! Load the instrument file
    call c%load_instrument_file(nside_beam, nmaps_beam, pol_beam, cpar%comm_chain)

    ! Allocate sidelobe convolution data structures (only used if correct_sl = .true.)
    ! SPIDER has no sidelobe modeling currently
    allocate(c%slconv(c%ndet,c%nhorn))

    call timer%stop(TOD_INIT, id_abs)

  end function constructor_spider

  !**************************************************
  !             Driver routine
  !**************************************************
  module subroutine process_SPIDER_tod(self, chaindir, chain, iter, handle, map_in, delta, map_out, rms_out, map_gain)
    !
    ! Routine that processes the SPIDER time ordered data.
    ! Samples correlated noise and noise PSD params, finds and removes jumps,
    ! performs data selection, computes chi square, and bins maps and rms.
    ! Bandpass, gain, and sidelobe steps are currently disabled.
    !
    ! Arguments:
    ! ----------
    ! self:     pointer of comm_SPIDER_tod class
    !           Points to output of the constructor
    ! chaindir: string
    !           Directory for output files
    ! chain:    integer
    !           Index number of the chain being run
    ! iter:     integer
    !           Gibbs iteration number
    ! handle:   planck_rng derived type
    !           Healpix definition for random number generation
    !           so that the same sequence can be resumed later on from that same point
    ! map_in:   array
    !           Array of dimension (ndet,ndelta) with pointer to maps,
    !           with both access to maps and changing them.
    !           ndet is the number of detectors and
    !           ndelta is the number of bandpass deltas being considered
    ! delta:    array
    !           Array of bandpass corrections with dimensions (0:ndet,npar,ndelta)
    !           where ndet is number of detectors, npar is number of parameters
    !           and ndelta is the number of bandpass deltas being considered
    ! map_gain: array, optional
    !           Array of dimension (ndet) with pointers to maps of a known sky
    !           component, used as the signal template for absolute calibration.
    !           Cached in the pixcache but currently unused, since gain sampling
    !           is disabled
    ! Returns:
    ! ----------
    ! map_out: comm_map class
    !          Final output map after TOD processing combined for all detectors
    ! rms_out: comm_map class
    !          Final output rms map after TOD processing combined for all detectors

    implicit none
    class(comm_SPIDER_tod),                   intent(inout) :: self
    character(len=*),                         intent(in)    :: chaindir
    integer(i4b),                             intent(in)    :: chain, iter
    type(planck_rng),                         intent(inout) :: handle
    type(map_ptr),       dimension(1:,1:),    intent(inout) :: map_in       ! (ndet,ndelta)
    real(dp),            dimension(0:,1:,1:), intent(inout) :: delta        ! (0:ndet,npar,ndelta) BP corrections
    class(comm_map),                          intent(inout) :: map_out      ! Combined output map
    class(comm_map),                          intent(inout) :: rms_out      ! Combined output rms
    type(map_ptr),     dimension(:),   intent(inout), optional :: map_gain

    real(dp)            :: t1, t2
    integer(i4b)        :: i, j, k, h, l, ierr, ndelta, nside, npix, nmaps, oper_default, oper_gain
    logical(lgt)        :: select_data, sample_abs_bandpass, sample_rel_bandpass, output_scanlist, sample_gain
    class(comm_binmap), pointer   :: binmap
    type(comm_scandata) :: sd
    character(len=4)    :: ctext, myid_text
    character(len=6)    :: samptext, scantext
    character(len=512)  :: prefix, postfix, prefix4D, filename
    character(len=512), allocatable, dimension(:) :: slist
    real(sp), allocatable, dimension(:)       :: sigma0
    real(sp), allocatable, dimension(:,:)     :: s_buf
    real(sp), allocatable, dimension(:,:,:)   :: d_calib
    real(sp), allocatable, dimension(:,:,:,:) :: m_gain
    real(dp), allocatable, dimension(:,:)     :: chisq_S, m_buf

    real(sp),     allocatable, dimension(:,:)   :: tod_gapfill, s_jump_before
    ! Old spider jump handling real(sp),     allocatable, dimension(:,:,:) :: jump_calib
    integer(i4b), allocatable, dimension(:,:)   :: jumps, offset_range, jumpflag_range
    real(sp),     allocatable, dimension(:)     :: offset_level
    ! Old spider jump handling class(comm_binmap), pointer                 :: jump_map
    character(len=4)                            :: it_label
    logical(lgt)                                :: debug
    real(sp),    allocatable, dimension(:)      :: test_array

    call int2string(iter, ctext)
    call int2string(iter, it_label)
    call update_status(status, "tod_start"//ctext)
    call timer%start(TOD_TOT, self%band)

    ! Toggle optional operations
    sample_rel_bandpass   = .false. !size(delta,3) > 1      ! Sample relative bandpasses if more than one proposal sky
    sample_abs_bandpass   = .false.                ! don't sample absolute bandpasses
    select_data           = (iter>4) !self%first_call        ! performs data selection from iter 5 onwards
    output_scanlist       = mod(iter-1,10) == 0    ! only output scanlist every 10th iteration
    ! If we want to gain sample, start after the first iteration
    sample_gain           = (iter > 1) .and. .false.   ! Use fixed TOD-file gains (cal_fwhm_29) for now. 

    ! Initialize local variables
    ndelta          = size(delta,3)
    self%n_bp_prop  = ndelta
    nside           = map_out%info%nside
    nmaps           = map_out%info%nmaps
    npix            = 12*nside**2
    self%output_n_maps = 3
    if (self%output_aux_maps > 0) then
       if (mod(iter-1,self%output_aux_maps) == 0) self%output_n_maps = 9
    end if

    oper_default = get_sd_operation_code([SD_TOT,SD_BASE,SD_IND,SD_MASK,SD_TOD,&
       & SD_SKY,SD_BP,SD_NCORR,SD_JUMP])
    ! Removed SD_ORB, spider doesn't really see orb_dp variations with a 15 day flight, 
    ! plus with large scale filtering
    ! Removed SD_INST, no instrument corrections at this time
    ! Removed SD_SL, we are not using it, and without extra plumbing this will crash when correct_sl = .false., like now
    ! Add SD_GAIN only if BAND_TOD_ABSCAL_COMP calibrates against map_gain
    oper_gain = get_sd_operation_code([SD_TOT,SD_BASE,SD_IND,SD_MASK,SD_TOD,&
       & SD_SKY,SD_BP, SD_JUMP])

    call int2string(chain, ctext)
    call int2string(iter, samptext)
    call int2string(self%myid, myid_text)
    prefix = trim(chaindir) // '/tod_' // trim(self%freq) // '_'
    postfix = '_c' // ctext // '_k' // samptext // '.fits'

    ! Initialize index-based sky map and mask
    call self%pixcache%init_map_mask(map_in, self%bitmask, map_gain=map_gain, scale=1e-6)

    ! Precompute far sidelobe Conviqt structures
    if (self%correct_sl) then
       call timer%start(TOD_SL_PRE, self%band)

       if (self%myid == 0) write(*,*) 'Precomputing sidelobe convolved sky'
       do i = 1, self%ndet
          !TODO: figure out why this is rotated
          call map_in(i,1)%p%YtW()  ! Compute sky a_lms
          self%slconv(i,1)%p => comm_conviqt(self%myid_shared, self%comm_shared, &
             & self%myid_inter, self%comm_inter, self%slbeam(i)%p%info%nside, &
             & 100, 3, 100, self%slbeam(i)%p, map_in(i,1)%p, 2)
       end do
       call timer%stop(TOD_SL_PRE, self%band)
    end if
    !    write(*,*) 'qqq', self%myid
    !    if (.true. .or. self%myid == 78) write(*,*) 'a', self%myid, self%correct_sl, self%ndet, self%slconv(1)%p%psires
 !!$    call mpi_finalize(ierr)
 !!$    stop

    call update_status(status, "tod_init")

    !------------------------------------
    ! Perform main sampling steps
    !------------------------------------
    !   Gains are initialized from the TOD scalars.
    !   When sampled, gain = gain0(0) + gain0(det) + dgain(scan,det)
    !   abscal sets global, relcal sets per-det, deltaG sets per-scan gain
    if (sample_gain) then
      call sample_calibration(self, 'abscal', oper_gain, handle)
      call sample_calibration(self, 'relcal', oper_gain, handle)
      call sample_calibration(self, 'deltaG', oper_gain, handle, smooth=.true.)
      call sample_gain_psd(self, handle)
   end if

    ! Prepare intermediate data structures
    binmap => comm_binmap(self, .true., sample_rel_bandpass)
    ! Old jump map handling jump_map => comm_binmap(self, .true., sample_rel_bandpass)
    if (sample_abs_bandpass .or. sample_rel_bandpass) then
       allocate(chisq_S(self%ndet,size(delta,3)))
       chisq_S = 0.d0
    end if
    if (output_scanlist) then
       allocate(slist(self%nscan))
       slist   = ''
    end if

    ! Perform loop over scans
    if (self%myid == 0) write(*,*) '   --> Sampling ncorr, xi_n, maps'
    do i = 1, self%nscan

       ! Skip scan if no accepted data
       if (.not. any(self%scans(i)%d%accept)) cycle
       call wall_time(t1)

       ! Prepare data
       ! call init_scan_data(self, i, oper_default, TODMASK_NCORR, sd)
       call init_scan_data(self, i, oper_default, TODMASK_NCORR, sd)

       ! Calling Simulation Routine
!!$        if (self%enable_tod_simulations) then
!!$           call simulate_tod(self, i, sd%s_tot, sd%n_corr, handle)
!!$           call dealloc_scan_data(sd)
!!$           cycle
!!$        end if

       ! REMOVE JUMPS ----------------------------------
       ! Note that sd%S_JUMP keeps track of detector jump correction amplitude (in raw TOD units)
       allocate(jumps(sd%ntod, sd%ndet))
       allocate(tod_gapfill(sd%ntod, sd%ndet))
       allocate(test_array(sd%ntod))
       s_jump_before = sd%s_jump ! jumps already subtracted from sd%tod by init_scan_data

       debug = .false.

       do j = 1, sd%ndet

          ! call tod2file(trim(adjustl(chaindir))//'/psi_'//trim(adjustl(self%label(j)))//'.txt', sd%psi(:,j,1))

          ! FIX Mathew Galloway added it on 2025-01-23 in commit 9fe6d319. The commit message is:
          ! "working version of spider loop, contains unknown memory error that is mysteriously
          ! fixed by print statements"
          if (self%scans(i)%chunk_num == 295 .and. self%scans(i)%d(j)%label == 'x3r03c00') then
             write(*,*) "processing 295 x3r03c00, accept=", self%scans(i)%d(j)%accept
          end if

          ! Throw away detectors that are more than 80% flagged. Also throw away detectors that don't have a partner.
          if ((count(iand(sd%flag(:,j), self%flag0) /= 0) > 0.8*sd%ntod) .or. (.not. self%scans(i)%d(j)%accept) .or. (j==self%partner(j))) then
             self%scans(i)%d(j)%accept = .false.
             cycle
          end if

          ! s_jump and the jump flags from previous Gibbs iterations were filled
          ! by construct_jump_corr_SPIDER inside init_scan-data (not subtracted
          ! from sd%tod, spur level 1)

          ! Scanning for jumps
          if (.true.) then
             call jump_scan(                                 &
                & sd%tod(:,j) - sd%s_sky(:,j,0,1),           &
                & sd%flag(:,j),                              &
                & jumps(:,j),                                &
                & offset_range,                              &
                & offset_level,                              &
                & handle,                                    &
                & jumpflag_range,                            &
                & it_label,                                  &
                & chaindir,                                  &
                & debug)

             ! Add offsets to persistent list
             if (.not. allocated(self%scans(i)%d(j)%offset_range)) then
                allocate(self%scans(i)%d(j)%offset_range(size(offset_level),2))
                allocate(self%scans(i)%d(j)%offset_level(size(offset_level)))

                self%scans(i)%d(j)%offset_range = offset_range
                self%scans(i)%d(j)%offset_level = offset_level
             else
                call update_offset_list(              &
                   & offset_range,                    &
                   & offset_level,                    &
                   & self%scans(i)%d(j)%offset_range, &
                   & self%scans(i)%d(j)%offset_level)
             end if

             ! Add jump flags to persistent list that survives until the next Gibbs iteration
             if (allocated(jumpflag_range)) then
                if (.not. allocated(self%scans(i)%d(j)%jumpflag_range)) then
                   allocate(self%scans(i)%d(j)%jumpflag_range(size(jumpflag_range)/2,2))
                   self%scans(i)%d(j)%jumpflag_range = jumpflag_range
                else
                   call update_jumpflag(jumpflag_range, self%scans(i)%d(j)%jumpflag_range)
                end if
             end if

             ! Create offset template to be subtracted from tod
             call expand_offset_list(                &
                & self%scans(i)%d(j)%offset_range,  &
                & self%scans(i)%d(j)%offset_level,  &
                & sd%s_jump(:,j))

             ! Keep sd%tod = raw TOD - s_jump: subtract only the jumps found from this iteration
             sd%tod(:,j) = sd%tod(:,j) - (sd%s_jump(:,j) - s_jump_before(:,j))

          end if

          ! Create gap-less and jump subtracted TOD, called 'tod_gapfill'
          call gap_fill_linear(           &
             & sd%tod(:,j),               &
             & sd%flag(:,j),              &
             & tod_gapfill(:,j),          &
             & handle,                    &
             & .true.)

          if (allocated(offset_range))   deallocate(offset_range)
          if (allocated(offset_level))   deallocate(offset_level)
          if (allocated(jumpflag_range)) deallocate(jumpflag_range)

          if (debug) then
             call tod2file(trim(adjustl(chaindir))//'/tod_'//trim(adjustl(self%label(j)))//'_'//trim(adjustl(it_label))//'.txt',         sd%tod(:,j))
             call tod2file(trim(adjustl(chaindir))//'/flag_'//trim(adjustl(self%label(j)))//'_'//trim(adjustl(it_label))//'.txt',        sd%flag(:,j))
             call tod2file(trim(adjustl(chaindir))//'/s_sky_'//trim(adjustl(self%label(j)))//'_'//trim(adjustl(it_label))//'.txt',       sd%s_sky(:,j,0,1))
             call tod2file(trim(adjustl(chaindir))//'/s_jump_'//trim(adjustl(self%label(j)))//'_'//trim(adjustl(it_label))//'.txt',      sd%s_jump(:,j))
             call tod2file(trim(adjustl(chaindir))//'/tod_gapfill_'//trim(adjustl(self%label(j)))//'_'//trim(adjustl(it_label))//'.txt', tod_gapfill(:,j))
             call tod2file(trim(adjustl(chaindir))//'/s_tot_'//trim(adjustl(self%label(j)))//'_'//trim(adjustl(it_label))//'.txt',       sd%s_tot(:,j,0,1))
          end if
       end do

       deallocate(s_jump_before)
       
       ! Sample correlated noise
       !  HFI branch originally just had: call sample_n_corr(self, sd, handle)
       ! spider_harald branch had: call sample_n_corr(self, tod_gapfill, handle, i, 1.0-sd%flag, sd%s_tot, sd%n_corr, sd%pix(:,:,1), dospike=.true.)
       ! Need to modify the sd%mask argument to include the jump sd%flag field as well
       where (iand(sd%flag, 1) /= 0) sd%mask = 0
       call sample_n_corr(self, sd, handle, dospike=.true.) ! Spike finding currently not working anyways

       if (debug) then
          do j = 1, sd%ndet
             call tod2file(trim(adjustl(chaindir))//'/n_corr_'//trim(adjustl(it_label))//'.txt', sd%n_corr(:,j))
             call tod2file(trim(adjustl(chaindir))//'/mask_'//trim(adjustl(it_label))//'.txt', sd%mask(:,j))
          end do
       end if

       ! Stage 2: use n_corr to find jumps (first iter only)
       if ((iter==1) .and. .true.) then
          s_jump_before = sd%s_jump                 ! take a copy before stage 2

          do j = 1, sd%ndet
             ! call tod2file(trim(dir_name)//'res_test_'//trim(it_text)//'.txt', tod_gapfill(:,j)-s_sky(:,j))
             if (.not. self%scans(i)%d(j)%accept) cycle
             call jump_scan_stage2(        &
                & sd%n_corr(:,j),          &
                & sd%flag(:,j),            &
                & jumps(:,j),              &
                & offset_range,            &
                & offset_level,            &
                & handle,                  &
                & jumpflag_range,          &
                & it_label,                &
                & chaindir)

            !  call expand_offset_list( &
            !     & offset_range,       &
            !     & offset_level,       &
            !     & sd%s_jump(:,j))

             ! call tod2file(trim(dir_name)//'s_jump_test_'//trim(it_text)//'.txt', s_jump(:,j))
             ! call tod2file(trim(dir_name)//'flag_after_test_'//trim(it_text)//'.txt', flag(:,j))

             ! Add offsets to persistent list
             if (.not. allocated(self%scans(i)%d(j)%offset_range)) then
                allocate(self%scans(i)%d(j)%offset_range(size(offset_level),2))
                allocate(self%scans(i)%d(j)%offset_level(size(offset_level)))

                self%scans(i)%d(j)%offset_range = offset_range
                self%scans(i)%d(j)%offset_level = offset_level
             else
                call update_offset_list(              &
                   & offset_range,                    &
                   & offset_level,                    &
                   & self%scans(i)%d(j)%offset_range, &
                   & self%scans(i)%d(j)%offset_level)
             end if

             call expand_offset_list(              &
                & self%scans(i)%d(j)%offset_range, &
                & self%scans(i)%d(j)%offset_level, &
                & sd%s_jump(:,j))

             ! Add jump flags to persistent list
             if (allocated(jumpflag_range)) then
                if (.not. allocated(self%scans(i)%d(j)%jumpflag_range)) then
                   allocate(self%scans(i)%d(j)%jumpflag_range(size(jumpflag_range)/2,2))
                   self%scans(i)%d(j)%jumpflag_range = jumpflag_range
                else
                   call update_jumpflag( &
                      & jumpflag_range,  &
                      & self%scans(i)%d(j)%jumpflag_range)
                end if
             end if

             if (allocated(jumpflag_range)) deallocate(jumpflag_range)
             if (allocated(offset_level))   deallocate(offset_level)
             if (allocated(offset_range))   deallocate(offset_range)

          end do

          ! Stage 2 moved offsets from n_corr into s_jump; remove them from n_corr and sd%tod
          sd%n_corr = sd%n_corr - (sd%s_jump - s_jump_before)
          sd%tod    = sd%tod    - (sd%s_jump - s_jump_before)
          deallocate(s_jump_before)

          ! Exclude the newly flagged jump regions from the noise fit and chisq
          where (iand(sd%flag, 1) /= 0) sd%mask = 0
       end if

       ! Compute noise spectrum parameters
       call sample_noise_psd(self, sd, handle, chaindir)

       ! Compute chisquare
       call timer%start(TOD_CHISQ, self%band)
       do j = 1, sd%ndet
          if (.not. self%scans(i)%d(j)%accept) cycle
          call self%compute_tod_chisq(sd, j)
       end do
       call timer%stop(TOD_CHISQ, self%band)

       ! Select data
       if (select_data) call remove_bad_data(self, i, sd%flag)

       ! Compute chisquare for bandpass fit
       if (sample_abs_bandpass) call compute_chisq_abs_bp(self, i, sd, chisq_S)

       ! Compute binned map
       allocate(d_calib(self%output_n_maps,sd%ntod, sd%ndet))

       ! Original spider_harald method: call compute_calibrated_data(self, i, sd, d_calib, jump_template=s_jump)
       ! sd%tod is already jump-subtracted. init_scan_data loads the new jumps found above
       call compute_calibrated_data(self, i, sd, d_calib)

       ! Old spider jump handling allocate(jump_calib(1, sd%ntod, sd%ndet))
       ! Old spider jump handling jump_calib(1,:,:) = sd%s_jump

       ! Bin TOD
       call bin_TOD(self, i, sd%pix(:,:,1), sd%psi(:,:,1), sd%flag, d_calib, binmap)
       ! Old spider jump handling call bin_TOD(self, i, sd%pix(:,:,1), sd%psi(:,:,1), sd%flag, jump_calib, jump_map)

       ! Update scan list
       call wall_time(t2)
       self%scans(i)%proctime   = self%scans(i)%proctime   + t2-t1
       self%scans(i)%n_proctime = self%scans(i)%n_proctime + 1
       if (output_scanlist) then
          write(slist(i),*) self%scanid(i), '"',trim(self%hdfname(i)), &
             & '"', real(self%scans(i)%proctime/self%scans(i)%n_proctime,sp),&
             & real(self%spinaxis(i,:),sp)
       end if

       ! Clean up
       call dealloc_scan_data(sd)
       deallocate(d_calib)
       deallocate(jumps, tod_gapfill, test_array) ! Old spider jump handling jump_calib

    end do

    if (self%myid == 0) write(*,*) '   --> Finalizing maps, bp'

    ! Output latest scan list with new timing information
    if (output_scanlist) call self%output_scan_list(slist)

    ! Solve for maps
    call synchronize_binmap(binmap, self)
    ! Old spider jump handling call synchronize_binmap(jump_map, self)

    if (sample_rel_bandpass) then
       call finalize_binned_map(self, binmap, rms_out, 1.d6, chisq_S=chisq_S)
    else
       call finalize_binned_map(self, binmap, rms_out, 1.d6)
    end if
    map_out%map = binmap%outmaps(1)%p%map

    ! Old spider jump handling call finalize_binned_map(self, jump_map, rms_out, 1.d6)

    ! Sample bandpass parameters
    if (sample_rel_bandpass .or. sample_abs_bandpass) then
       call sample_bp(self, handle, chisq_S, delta)
       self%bp_delta = delta(:,:,1)
    end if

    ! Output maps to disk
    call map_out%writeFITS(trim(prefix)//'map'//trim(postfix))
    call rms_out%writeFITS(trim(prefix)//'rms'//trim(postfix))
    if (self%output_n_maps > 1) call binmap%outmaps(2)%p%writeFITS(trim(prefix)//'res'//trim(postfix))
    if (self%output_n_maps > 2) call binmap%outmaps(3)%p%writeFITS(trim(prefix)//'ncorr'//trim(postfix))
    if (self%output_n_maps > 3) call binmap%outmaps(4)%p%writeFITS(trim(prefix)//'bpcorr'//trim(postfix))
    if (self%output_n_maps > 8) call binmap%outmaps(9)%p%writeFITS(trim(prefix)//'jumps'//trim(postfix))
    ! Old spider jump map handling
    ! call jump_map%outmaps(1)%p%writeFITS(trim(prefix)//'jumps'//trim(postfix))

    ! Clean up
    call deallocate_binmap(binmap)
    ! Old spider jump handling call deallocate_binmap(jump_map)
    if (allocated(slist)) deallocate(slist)
    if (self%correct_sl) then
       do i = 1, self%ndet
          do h = 1, self%nhorn
             call self%slconv(i,h)%p%dealloc(); deallocate(self%slconv(i,h)%p)
          end do
       end do
    end if

    ! Parameter to check if this is first time routine has been called
    self%first_call = .false.

    call update_status(status, "tod_end"//ctext)
    call timer%stop(TOD_TOT, self%band)

  end subroutine process_SPIDER_tod

  module subroutine read_tod_inst_SPIDER(self, file)
    !
    ! Reads SPIDER-specific common fields from TOD fileset
    !
    ! Arguments:
    ! ----------
    ! self:     derived class (comm_SPIDER_tod)
    !           SPIDER-specific TOD object
    ! file:     derived type (hdf_file)
    !           Already open HDF file handle; only root includes this
    !
    ! Returns
    ! ----------
    ! None, but updates self
    !
    implicit none
    class(comm_SPIDER_tod),                 intent(inout)          :: self
    type(hdf_file),                      intent(in),   optional :: file
  end subroutine read_tod_inst_SPIDER

  module subroutine read_scan_inst_SPIDER(self, file, slabel, detlabels, scan)
    !
    ! Reads SPIDER-specific scan information from TOD fileset
    !
    ! Arguments:
    ! ----------
    ! self:     derived class (comm_SPIDER_tod)
    !           SPIDER-specific TOD object
    ! file:     derived type (hdf_file)
    !           Already open HDF file handle
    ! slabel:   string
    !           Scan label, e.g., "000001/"
    ! detlabels: string (array)
    !           Array of detector labels, e.g., ["x1r01c09", "x1r02c09"]
    ! scan:     derived class (comm_scan)
    !           Scan object
    !
    ! Returns
    ! ----------
    ! None, but updates scan object
    !
    implicit none
    class(comm_SPIDER_tod),              intent(in)    :: self
    type(hdf_file),                      intent(in)    :: file
    character(len=*),                    intent(in)    :: slabel
    character(len=*), dimension(:),      intent(in)    :: detlabels
    class(comm_scan),                    intent(inout) :: scan
  end subroutine read_scan_inst_SPIDER

  module subroutine initHDF_SPIDER(self, chainfile, path)
    !
    ! Initializes SPIDER-specific TOD parameters from existing chain file
    !
    ! Arguments:
    ! ----------
    ! self:     derived class (comm_SPIDER_tod)
    !           SPIDER-specific TOD object
    ! chainfile: derived type (hdf_file)
    !           Already open HDF file handle to existing chainfile
    ! path:   string
    !           HDF path to current dataset, e.g., "000001/tod/SPIDER_90"
    !
    ! Returns
    ! ----------
    ! None
    !
    implicit none
    class(comm_SPIDER_tod),              intent(inout)  :: self
    type(hdf_file),                      intent(in)     :: chainfile
    character(len=*),                    intent(in)     :: path
  end subroutine initHDF_SPIDER

  module subroutine dumpToHDF_SPIDER(self, chainfile, path)
    !
    ! Writes SPIDER-specific TOD parameters to existing chain file
    !
    ! Arguments:
    ! ----------
    ! self:     derived class (comm_SPIDER_tod)
    !           SPIDER-specific TOD object
    ! chainfile: derived type (hdf_file)
    !           Already open HDF file handle to existing chainfile
    ! path:   string
    !           HDF path to current dataset, e.g., "000001/tod/030"
    !
    ! Returns
    ! ----------
    ! None
    !
    implicit none
    class(comm_SPIDER_tod),              intent(in)     :: self
    type(hdf_file),                      intent(in)     :: chainfile
    character(len=*),                    intent(in)     :: path
  end subroutine dumpToHDF_SPIDER

  module subroutine construct_jump_corr_SPIDER(self, sd, det)
    implicit none
    class(comm_SPIDER_tod),              intent(in)     :: self
    class(comm_scandata),                intent(inout)  :: sd
    integer(i4b),                        intent(in), optional :: det

    integer(i4b) :: j, d, k

    ! If there are many detectors, loop over them. Else, handle det only
    do j = 1, sd%ndet
       d = j; if (present(det)) d = det
       sd%s_jump(:,j) = 0.
       ! Skip detectors that were rejected
       if (.not. self%scans(sd%scan)%d(d)%accept) cycle

       ! Offsets found in previous Gibbs iters (none before the first jump search)
       ! Fill the values of s_jump
       if (allocated(self%scans(sd%scan)%d(d)%offset_range)) then
          call expand_offset_list(self%scans(sd%scan)%d(d)%offset_range, &
          & self%scans(sd%scan)%d(d)%offset_level, sd%s_jump(:,j))
       end if

       ! Flag and mask the samples over each jump. The mask was already built
       ! from the flags earlier in init_scan_data, so zero it here as well
       if (allocated(self%scans(sd%scan)%d(d)%jumpflag_range)) then
          call add_jumpflags(self%scans(sd%scan)%d(d)%jumpflag_range, sd%flag(:,j))
          ! If the mask already exists, zero its value over the jumps
          if (allocated(sd%mask)) then
             do k = 1, size(self%scans(sd%scan)%d(d)%jumpflag_range, 1)
                sd%mask(self%scans(sd%scan)%d(d)%jumpflag_range(k,1): &
                   &    self%scans(sd%scan)%d(d)%jumpflag_range(k,2), j) = 0.
             end do
          end if
       end if
    end do


   end subroutine construct_jump_corr_SPIDER


  module subroutine write2file(filename, iter, param)
    implicit none

    character(len=*), intent(in)         :: filename
    real(dp), intent(in)                 :: param
    integer(i4b), intent(in)             :: iter

    integer(i4b)                           :: unit, io_error
    logical                                :: existing

    unit = 22

    inquire(file=trim(filename),exist=existing)
    if (existing) then
       open(unit,file=trim(filename),status='old',position='append',action='write',iostat=io_error)
    else
       open(unit,file=trim(filename),status='replace',action='write',iostat=io_error)
    end if

    write(unit,*), iter, param

    close(unit)
  end subroutine write2file

end submodule comm_tod_SPIDER_smod
