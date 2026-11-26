module updateWPS_mod
   !
   ! This module handles the time advance of the poloidal potential w,
   ! the pressure p and the entropy s in one single matrix per degree.
   ! It contains the computation of the implicit terms and the linear
   ! solves.
   !

   use omp_lib
   use precision_mod
#ifdef USE_GPU
   use mem_alloc, only: bytes_allocated, gpu_bytes_allocated
#else
   use mem_alloc, only: bytes_allocated
#endif
   use truncation, only: lm_max, n_r_max, l_max, m_min
   use radial_data, only: n_r_cmb,n_r_icb, nRstart, nRstop
   use radial_functions, only: or1, or2, rho0, rgrav, r, visc, dLvisc,    &
       &                       rscheme_oc, beta, dbeta, dLkappa, dLtemp0, &
       &                       ddLtemp0, alpha0, dLalpha0, ddLalpha0,     &
       &                       ogrun, kappa, orho1, dentropy0, temp0, l_R
   use physical_parameters, only: kbotv, ktopv, ktops, kbots, ra, opr, &
       &                          ViscHeatFac, ThExpNb, BuoFac,        &
       &                          CorFac, ktopp, ellipticity_cmb,      &
       &                          ellipticity_icb, ellip_fac_cmb,      &
       &                          ellip_fac_icb
   use num_param, only: dct_counter, solve_counter
   use init_fields, only: tops, bots, omegaOsz_ma1, tShift_ma1,        &
       &                  omegaOsz_ic1, tShift_ic1
   use blocking, only: lo_sub_map, lo_map, st_sub_map, llm, ulm, st_map
   use horizontal_data, only: hdif_V, hdif_S
   use logic, only: l_update_v, l_temperature_diff, l_RMS, l_full_sphere
   use RMS, only: DifPol2hInt, DifPolLMr
   use algebra, only: prepare_mat, solve_mat
#ifdef USE_GPU
   use algebra_hipfort, only: gpu_prepare_mat, gpu_solve_mat
#endif
   use communications, only: get_global_sum
   use parallel_mod, only: chunksize, rank, n_procs, get_openmp_blocks
   use radial_der, only: get_dddr, get_ddr, get_dr, get_dr_Rloc
   use constants, only: zero, one, two, three, four, third, half, pi, osq4pi
   use fields, only: work_LMloc
   use useful, only: abortRun, cc2real
   use time_schemes, only: type_tscheme
   use time_array, only: type_tarray
#ifdef USE_GPU
   use iso_c_binding
   use algebra_hipfort, only: gpu_blas_handle
#ifdef WITH_OMP_GPU
   use hipfort_check
   use hipfort_hipblas
#elif WITH_ACC_GPU
   use cublas
#endif
#endif

   implicit none

   private

   !-- Input of recycled work arrays:
   complex(cp), allocatable :: workB(:,:), workC(:,:)
#ifdef USE_GPU
   real(cp), allocatable, target :: rhs1(:,:,:), rhs(:)
#else
   real(cp), allocatable :: rhs1(:,:,:), rhs(:)
#endif
#ifdef USE_GPU
   real(cp), allocatable, target :: ps0Mat(:,:), ps0Mat_fac(:,:)
   integer, allocatable, target :: ps0Pivot(:)
   real(cp), allocatable, target :: wpsMat(:,:,:)
   integer, allocatable, target :: wpsPivot(:,:)
#else
   real(cp), allocatable :: ps0Mat(:,:), ps0Mat_fac(:,:)
   integer, allocatable :: ps0Pivot(:)
   real(cp), allocatable :: wpsMat(:,:,:)
   integer, allocatable :: wpsPivot(:,:)
#endif
   real(cp), allocatable :: wpsMat_fac(:,:,:)
   real(cp) :: Cor00_fac
   logical, public, allocatable :: lWPSmat(:)

   integer :: maxThreads

#ifdef USE_GPU
   integer, allocatable, target :: devInfo(:)
   type(gpu_blas_handle) :: handle
#endif

   public :: initialize_updateWPS, finalize_updateWPS, updateWPS, finish_exp_smat,&
   &         get_single_rhs_imp, assemble_single, finish_exp_smat_Rdist

contains

   subroutine initialize_updateWPS

      integer, pointer :: nLMBs2(:)

      nLMBs2(1:n_procs) => lo_sub_map%nLMBs2

      allocate( ps0Mat(2*n_r_max,2*n_r_max) )
      allocate( ps0Mat_fac(2*n_r_max,2) )
      allocate( ps0Pivot(2*n_r_max) )
      ps0Mat = 0.0_cp; ps0Mat_fac = 0.0_cp; ps0Pivot = 0
      bytes_allocated = bytes_allocated+(4*n_r_max+2)*n_r_max*SIZEOF_DEF_REAL &
      &                 +2*n_r_max*SIZEOF_INTEGER
      allocate( wpsMat(3*n_r_max,3*n_r_max,nLMBs2(1+rank)) )
      allocate(wpsMat_fac(3*n_r_max,2,nLMBs2(1+rank)))
      allocate ( wpsPivot(3*n_r_max,nLMBs2(1+rank)) )
      wpsMat = 0.0_cp; wpsMat_fac = 0.0_cp; wpsPivot = 0
      bytes_allocated = bytes_allocated+(9*n_r_max*nLMBs2(1+rank)+6*n_r_max* &
      &                 nLMBs2(1+rank))*SIZEOF_DEF_REAL+3*n_r_max*           &
      &                 nLMBs2(1+rank)*SIZEOF_INTEGER
#ifdef WITH_OMP_GPU
      !$omp target enter data map(alloc: ps0Mat, ps0Mat_fac, ps0Pivot, wpsMat, wpsMat_fac, wpsPivot)
      !$omp target update to(ps0Mat, ps0Mat_fac, ps0Pivot, wpsMat, wpsMat_fac, wpsPivot) nowait
#elif WITH_ACC_GPU
      !$acc enter data create(ps0Mat, ps0Mat_fac, ps0Pivot, wpsMat, wpsMat_fac, wpsPivot)
      !$acc kernels
      ps0Mat = 0.0_cp; ps0Mat_fac = 0.0_cp; ps0Pivot = 0
      wpsMat = 0.0_cp; wpsMat_fac = 0.0_cp; wpsPivot = 0
      !$acc end kernels
#endif
#ifdef USE_GPU
      gpu_bytes_allocated = gpu_bytes_allocated+(4*n_r_max+2)*n_r_max*SIZEOF_DEF_REAL &
      &                     +2*n_r_max*SIZEOF_INTEGER
      gpu_bytes_allocated = gpu_bytes_allocated+(9*n_r_max*nLMBs2(1+rank)+6*n_r_max* &
      &                     nLMBs2(1+rank))*SIZEOF_DEF_REAL+3*n_r_max*           &
      &                     nLMBs2(1+rank)*SIZEOF_INTEGER
#endif
      allocate( lWPSmat(0:l_max) )
      bytes_allocated = bytes_allocated+(l_max+1)*SIZEOF_LOGICAL

      allocate( workB(llm:ulm,n_r_max) )
      allocate( workC(llm:ulm,n_r_max) )
      bytes_allocated = bytes_allocated+2*(ulm-llm+1)*n_r_max*SIZEOF_DEF_COMPLEX
      workB(:,:) = zero; workC(:,:) = zero
#ifdef WITH_OMP_GPU
      !$omp target enter data map(alloc: workB, workC)
      !$omp target update to(workB, workC) nowait
#elif WITH_ACC_GPU
      !$acc enter data create(workB, workC)
      !$acc kernels
      workB(:,:) = zero; workC(:,:) = zero
      !$acc end kernels
#endif
#ifdef USE_GPU
      gpu_bytes_allocated = gpu_bytes_allocated+2*(ulm-llm+1)*n_r_max*SIZEOF_DEF_COMPLEX
#endif

#ifdef WITHOMP
      maxThreads=omp_get_max_threads()
#else
      maxThreads=1
#endif

      allocate( rhs1(3*n_r_max,2*lo_sub_map%sizeLMB2max,0:maxThreads-1) )
      rhs1(:,:,:) = 0.0_cp
      bytes_allocated=bytes_allocated+2*n_r_max*maxThreads* &
      &               lo_sub_map%sizeLMB2max*SIZEOF_DEF_COMPLEX

      allocate( rhs(2*n_r_max) )
      rhs(:) = 0.0_cp
      bytes_allocated=bytes_allocated+2*n_r_max*SIZEOF_DEF_REAL

#ifdef WITH_OMP_GPU
      !$omp target enter data map(alloc: rhs1, rhs)
      !$omp target update to(rhs1, rhs)
#elif WITH_ACC_GPU
      !$acc enter data create(rhs1, rhs)
      !$acc kernels
      rhs1(:,:,:) = 0.0_cp
      rhs(:) = 0.0_cp
      !$acc end kernels
#endif
#ifdef USE_GPU
      gpu_bytes_allocated=gpu_bytes_allocated+2*n_r_max*maxThreads* &
      &                   lo_sub_map%sizeLMB2max*SIZEOF_DEF_COMPLEX
      gpu_bytes_allocated=gpu_bytes_allocated+2*n_r_max*SIZEOF_DEF_REAL
#endif

      Cor00_fac=four/sqrt(three)

#ifdef USE_GPU
      allocate(devInfo(1))
      devInfo(1) = 0
#ifdef WITH_OMP_GPU
      call hipblasCheck(hipblasCreate(handle%handle))
      !$omp target enter data map(alloc: devInfo)
      !$omp target update to(devInfo)
#elif WITH_ACC_GPU
      handle%info = cublasCreate(handle%handle)
      !$acc enter data copyin(devInfo)
#endif
#endif

   end subroutine initialize_updateWPS
!-----------------------------------------------------------------------------
   subroutine finalize_updateWPS

#ifdef WITH_OMP_GPU
      !$omp target exit data map(delete: ps0Mat, ps0Mat_fac, ps0Pivot, wpsMat, wpsMat_fac, wpsPivot)
#elif WITH_ACC_GPU
      !$acc exit data delete(ps0Mat, ps0Mat_fac, ps0Pivot, wpsMat, wpsMat_fac, wpsPivot)
#endif
      deallocate( ps0Mat, ps0Mat_fac, ps0Pivot )
      deallocate( wpsMat, wpsMat_fac, wpsPivot, lWPSmat )
#ifdef WITH_OMP_GPU
      !$omp target exit data map(delete: rhs1, rhs)
      !$omp target exit data map(delete: workB, workC)
#elif WITH_ACC_GPU
      !$acc exit data delete(rhs1, rhs, workB, workC)
#endif
      deallocate( workB, workC, rhs1, rhs)

#ifdef USE_GPU
#ifdef WITH_OMP_GPU
      call hipblasCheck(hipblasDestroy(handle%handle))
      !$omp target exit data map(delete: devInfo)
#elif WITH_ACC_GPU
      handle%info = cublasDestroy(handle%handle)
      !$acc exit data delete(devInfo)
#endif
      deallocate(devInfo)
#endif

   end subroutine finalize_updateWPS
!-----------------------------------------------------------------------------
   subroutine updateWPS(time,w,dw,ddw,z10,dwdt,p,dp,dpdt,s,ds,dsdt,tscheme,lRmsNext)
      !
      !  updates the poloidal velocity potential w, the pressure p, the entropy
      !  and their radial derivatives.
      !

      !-- Input variables:
      class(type_tscheme), intent(in) :: tscheme
      real(cp),            intent(in) :: z10(n_r_max)
      logical,             intent(in) :: lRmsNext
      real(cp),            intent(in) :: time

      !-- Output variables
      type(type_tarray), intent(inout) :: dwdt
      type(type_tarray), intent(inout) :: dpdt
      type(type_tarray), intent(inout) :: dsdt
      complex(cp),       intent(inout) :: w(llm:ulm,n_r_max)
      complex(cp),       intent(inout) :: dw(llm:ulm,n_r_max)
      complex(cp),       intent(out)   :: ddw(llm:ulm,n_r_max)
      complex(cp),       intent(inout) :: p(llm:ulm,n_r_max)
      complex(cp),       intent(out)   :: dp(llm:ulm,n_r_max)
      complex(cp),       intent(out) :: s(llm:ulm,n_r_max)
      complex(cp),       intent(inout) :: ds(llm:ulm,n_r_max)

      !-- Local variables:
      integer :: l1,m1          ! degree and order
      integer :: lm1,lm         ! position of (l,m) in array
      integer :: nLMB2, nLMB
      integer :: nR             ! counts radial grid points
      integer :: n_r_out         ! counts cheb modes

      integer, pointer :: nLMBs2(:),lm2l(:),lm2m(:)
      integer, pointer :: sizeLMB2(:,:),lm2(:,:)
      integer, pointer :: lm22lm(:,:,:),lm22l(:,:,:),lm22m(:,:,:)
      complex(cp), pointer :: dwdt_ptr(:,:)

      integer :: nChunks,iChunk,lmB0,size_of_last_chunk,threadid

      if ( .not. l_update_v ) return

      nLMBs2(1:n_procs) => lo_sub_map%nLMBs2
      sizeLMB2(1:,1:) => lo_sub_map%sizeLMB2
      lm22lm(1:,1:,1:) => lo_sub_map%lm22lm
      lm22l(1:,1:,1:) => lo_sub_map%lm22l
      lm22m(1:,1:,1:) => lo_sub_map%lm22m
      lm2(0:,0:) => lo_map%lm2
      lm2l(1:lm_max) => lo_map%lm2l
      lm2m(1:lm_max) => lo_map%lm2m
      dwdt_ptr(llm:,1:) => dwdt%expl(llm:,1:,tscheme%istage)

      nLMB=1+rank

      !-- Now assemble the right hand side and store it in work_LMloc, dp and ds
      call tscheme%set_imex_rhs(work_LMloc, dwdt)
      call tscheme%set_imex_rhs(dp, dpdt)
      call tscheme%set_imex_rhs(ds, dsdt)

#ifndef USE_GPU
      !$omp parallel default(shared)
#endif

#ifdef USE_GPU
      !$omp single
      call solve_counter%start_count()
      !$omp end single

      !-- MPI Level
      do nLMB2=1,nLMBs2(nLMB)
         l1=lm22l(1,nLMB2,nLMB)

         if ( l1 == 0 ) then
            lm1=lm2(0,0)
            if ( .not. lWPSmat(l1) ) then
               call get_ps0Mat(tscheme,ps0Mat,ps0Pivot,ps0Mat_fac)
               lWPSmat(l1)=.true.
            end if
#ifdef WITH_OMP_GPU
            !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
            !$acc parallel loop
#endif
            do nR=1,n_r_max
               rhs(nR)        =real(ds(lm1,nR))
               rhs(nR+n_r_max)=real(dwdt_ptr(lm1,nR))+&
               &               Cor00_fac*CorFac*or1(nR)*z10(nR)
            end do
#ifdef WITH_OMP_GPU
            !$omp end target teams distribute parallel do
            !$omp target
#elif WITH_ACC_GPU
            !$acc end parallel
            !$acc kernels
#endif
            rhs(1)        =real(tops(0,0))
            rhs(n_r_max)  =real(bots(0,0))
            rhs(n_r_max+1)=0.0_cp
#ifdef WITH_OMP_GPU
            !$omp end target
            !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
            !$acc end kernels
            !$acc parallel loop
#endif
            do nR=1,2*n_r_max
               rhs(nR)=rhs(nR)*ps0Mat_fac(nR,1)
            end do
#ifdef WITH_OMP_GPU
            !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
            !$acc end parallel
#endif

            call gpu_solve_mat(ps0Mat,2*n_r_max,2*n_r_max,ps0Pivot,rhs,handle,devInfo)

            !-- Rescale solution
#ifdef WITH_OMP_GPU
            !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
            !$acc parallel loop
#endif
            do nR=1,2*n_r_max
               rhs(nR)=rhs(nR)*ps0Mat_fac(nR,2)
            end do
#ifdef WITH_OMP_GPU
            !$omp end target teams distribute parallel do
            !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
            !$acc end parallel
            !$acc parallel loop
#endif
            do n_r_out=1,rscheme_oc%n_max
               s(lm1,n_r_out)=rhs(n_r_out)
               p(lm1,n_r_out)=rhs(n_r_out+n_r_max)
               w(lm1,n_r_out)=zero
            end do
#ifdef WITH_OMP_GPU
            !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
            !$acc end parallel loop
#endif

         else ! l1 /= 0

            if ( .not. lWPSmat(l1) ) then
               call get_wpsMat(tscheme, l1, hdif_V(l1), hdif_S(l1), &
                    &          wpsMat(:,:,nLMB2),                   &
                    &          wpsPivot(:,nLMB2), wpsMat_fac(:,:,nLMB2))
               lWPSmat(l1)=.true.
            end if

            !-- Assemble RHS
#ifdef WITH_OMP_GPU
            !$omp target teams distribute parallel do private(lm1, m1, nR)
#elif WITH_ACC_GPU
            !$acc parallel loop private(lm1, m1, nR)
#endif
            do lm=1,sizeLMB2(nLMB2,nLMB)
               lm1=lm22lm(lm,nLMB2,nLMB)
               m1=lm22m(lm,nLMB2,nLMB)

               rhs1(1,2*lm,0)            =0.0_cp
               rhs1(n_r_max,2*lm-1,0)    =0.0_cp
               rhs1(n_r_max,2*lm,0)      =0.0_cp
               rhs1(n_r_max+1,2*lm-1,0)  =0.0_cp
               rhs1(n_r_max+1,2*lm,0)    =0.0_cp
               rhs1(2*n_r_max,2*lm-1,0)  =0.0_cp
               rhs1(2*n_r_max,2*lm,0)    =0.0_cp
               rhs1(2*n_r_max+1,2*lm-1,0)= real(tops(l1,m1))
               rhs1(2*n_r_max+1,2*lm,0)  =aimag(tops(l1,m1))
               rhs1(3*n_r_max,2*lm-1,0)  = real(bots(l1,m1))
               rhs1(3*n_r_max,2*lm,0)    =aimag(bots(l1,m1))

               if ( l1 == 2 .and. m1 == 2 ) then
                  if ( ellipticity_cmb /= 0.0_cp ) then
                     rhs1(1,2*lm-1,0)=ellip_fac_cmb/real(l1*(l1+1),kind=cp) &
                     &                *cos(omegaOsz_ma1*(time+tShift_ma1))
                     rhs1(1,2*lm,0)  =ellip_fac_cmb/real(l1*(l1+1),kind=cp) &
                     &                *sin(omegaOsz_ma1*(time+tShift_ma1))
                  end if

                  if ( ellipticity_icb /= 0.0_cp ) then
                     rhs1(n_r_max,2*lm-1,0)=ellip_fac_icb/real(l1*(l1+1),kind=cp) &
                     &                      *cos(omegaOsz_ic1*(time+tShift_ic1))
                     rhs1(n_r_max,2*lm,0)  =ellip_fac_icb/real(l1*(l1+1),kind=cp) &
                     &                      *sin(omegaOsz_ic1*(time+tShift_ic1))
                  end if
               end if

               do nR=2,n_r_max-1
                  !-- dp and ds used as work arrays here
                  rhs1(nR,2*lm-1,0)          = real(work_LMloc(lm1,nR))
                  rhs1(nR,2*lm,0)            =aimag(work_LMloc(lm1,nR))
                  rhs1(nR+n_r_max,2*lm-1,0)  = real(dp(lm1,nR))
                  rhs1(nR+n_r_max,2*lm,0)    =aimag(dp(lm1,nR))
                  rhs1(nR+2*n_r_max,2*lm-1,0)= real(ds(lm1,nR))
                  rhs1(nR+2*n_r_max,2*lm,0)  =aimag(ds(lm1,nR))
               end do

               rhs1(:,2*lm-1,0)=rhs1(:,2*lm-1,0)*wpsMat_fac(:,1,nLMB2)
               rhs1(:,2*lm,0)  =rhs1(:,2*lm,0)*wpsMat_fac(:,1,nLMB2)
            end do
#ifdef WITH_OMP_GPU
            !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
            !$acc end parallel
#endif

            lm=sizeLMB2(nLMB2,nLMB)
!! (OA) The second time 2*lm is added temporary; 
!! (OA) otherwise "Could not resolve generic procedure" at compilation
            call gpu_solve_mat(wpsMat(:,:,nLMB2),3*n_r_max,3*n_r_max, &
                 &             wpsPivot(:,nLMB2),rhs1(:,:,0),2*lm,2*lm,handle,devInfo)

            !-- Loop to reassemble fields
#ifdef WITH_OMP_GPU
            !$omp target teams distribute parallel do private(lm1, m1, n_r_out)
#elif WITH_ACC_GPU
            !$acc parallel loop private(lm1, m1, n_r_out)
#endif
            do lm=1,sizeLMB2(nLMB2,nLMB)
               lm1=lm22lm(lm,nLMB2,nLMB)
               m1=lm22m(lm,nLMB2,nLMB)

               ! rescale the solution with mat_fac(:,2)
               rhs1(:,2*lm-1,0)=rhs1(:,2*lm-1,0)*wpsMat_fac(:,2,nLMB2)
               rhs1(:,2*lm,0)  =rhs1(:,2*lm,0)*wpsMat_fac(:,2,nLMB2)

               if ( m1 > 0 ) then
                  do n_r_out=1,rscheme_oc%n_max
                     w(lm1,n_r_out)=cmplx(rhs1(n_r_out,2*lm-1,0), &
                     &                    rhs1(n_r_out,2*lm,0),cp)
                     p(lm1,n_r_out)=cmplx(rhs1(n_r_max+n_r_out,2*lm-1,0),&
                     &                    rhs1(n_r_max+n_r_out,2*lm,0),cp)
                     s(lm1,n_r_out)=cmplx(rhs1(2*n_r_max+n_r_out,2*lm-1,  &
                     &                    0),rhs1(2*n_r_max+n_r_out,&
                     &                    2*lm,0),cp)
                  end do
               else
                  do n_r_out=1,rscheme_oc%n_max
                     w(lm1,n_r_out)= cmplx(rhs1(n_r_out,2*lm-1,0),0.0_cp,kind=cp)
                     p(lm1,n_r_out)= cmplx(rhs1(n_r_max+n_r_out,2*lm-1,0), &
                                     &     0.0_cp,kind=cp)
                     s(lm1,n_r_out)= cmplx(rhs1(2*n_r_max+n_r_out,2*lm-1,0), &
                                     &     0.0_cp,kind=cp)
                  end do
               end if
            end do
#ifdef WITH_OMP_GPU
            !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
            !$acc end parallel
#endif
         end if
      end do   ! end of loop over l1 subblocks

      !$omp single
      call solve_counter%stop_count()
      !$omp end single
#else

      !$omp single
      call solve_counter%start_count()
      !$omp end single
      !$omp single
      ! each of the nLMBs2(nLMB) subblocks have one l value
      do nLMB2=1,nLMBs2(nLMB)
         !$omp task default(shared) &
         !$omp firstprivate(nLMB2) &
         !$omp private(lm,lm1,l1,m1,iChunk,nChunks,size_of_last_chunk,threadid)

         ! determine the number of chunks of m
         ! total number for l1 is sizeLMB2(nLMB2,nLMB)
         ! chunksize is given
         nChunks = (sizeLMB2(nLMB2,nLMB)+chunksize-1)/chunksize
         size_of_last_chunk = chunksize + (sizeLMB2(nLMB2,nLMB)-nChunks*chunksize)

         l1=lm22l(1,nLMB2,nLMB)
         if ( l1 == 0 ) then ! Spherically-symmetric, l=0 mode
            lm1 = lm2(0,0)

            if ( .not. lWPSmat(l1) ) then
               call get_ps0Mat(tscheme,ps0Mat,ps0Pivot,ps0Mat_fac)
               lWPSmat(l1)=.true.
            end if

            do nR=1,n_r_max
               rhs(nR)        =real(ds(lm1,nR))
               rhs(nR+n_r_max)=real(dwdt%expl(lm1,nR,tscheme%istage))+&
               &               Cor00_fac*CorFac*or1(nR)*z10(nR)
            end do
            rhs(1)        =real(tops(0,0))
            rhs(n_r_max)  =real(bots(0,0))
            rhs(n_r_max+1)=0.0_cp

            do nR=1,2*n_r_max
               rhs(nR)=rhs(nR)*ps0Mat_fac(nR,1)
            end do

            call solve_mat(ps0Mat,2*n_r_max,2*n_r_max,ps0Pivot,rhs)

            do nR=1,2*n_r_max
               rhs(nR)=rhs(nR)*ps0Mat_fac(nR,2)
            end do

            do n_r_out=1,rscheme_oc%n_max
               s(lm1,n_r_out)=rhs(n_r_out)
               p(lm1,n_r_out)=rhs(n_r_out+n_r_max)
               w(lm1,n_r_out)=zero
            end do

         else ! l1 /= 0

            if ( .not. lWPSmat(l1) ) then
               call get_wpsMat(tscheme, l1, hdif_V(l1), hdif_S(l1), wpsMat(:,:,nLMB2), &
                    &          wpsPivot(:,nLMB2), wpsMat_fac(:,:,nLMB2))
               lWPSmat(l1)=.true.
            end if

            do iChunk=1,nChunks
               !$omp task default(shared) &
               !$omp firstprivate(iChunk) &
               !$omp private(lmB0,lm,lm1,m1,nR,n_r_out) &
               !$omp private(threadid)

#ifdef WITHOMP
               threadid = omp_get_thread_num()
#else
               threadid = 0
#endif
               lmB0=(iChunk-1)*chunksize
               do lm=lmB0+1,min(iChunk*chunksize,sizeLMB2(nLMB2,nLMB))
                  lm1=lm22lm(lm,nLMB2,nLMB)
                  m1 =lm22m(lm,nLMB2,nLMB)

                  rhs1(1,2*lm-1,threadid)          =0.0_cp
                  rhs1(1,2*lm,threadid)            =0.0_cp
                  rhs1(n_r_max,2*lm-1,threadid)    =0.0_cp
                  rhs1(n_r_max,2*lm,threadid)      =0.0_cp
                  rhs1(n_r_max+1,2*lm-1,threadid)  =0.0_cp
                  rhs1(n_r_max+1,2*lm,threadid)    =0.0_cp
                  rhs1(2*n_r_max,2*lm-1,threadid)  =0.0_cp
                  rhs1(2*n_r_max,2*lm,threadid)    =0.0_cp
                  rhs1(2*n_r_max+1,2*lm-1,threadid)= real(tops(l1,m1))
                  rhs1(2*n_r_max+1,2*lm,threadid)  =aimag(tops(l1,m1))
                  rhs1(3*n_r_max,2*lm-1,threadid)  = real(bots(l1,m1))
                  rhs1(3*n_r_max,2*lm,threadid)    =aimag(bots(l1,m1))

                  if ( l1 == 2 .and. m1 == 2 ) then
                     if ( ellipticity_cmb /= 0.0_cp ) then
                        rhs1(1,2*lm-1,threadid)=ellip_fac_cmb/real(l1*(l1+1),kind=cp) &
                        &                       *cos(omegaOsz_ma1*(time+tShift_ma1))
                        rhs1(1,2*lm,threadid)  =ellip_fac_cmb/real(l1*(l1+1),kind=cp) &
                        &                       *sin(omegaOsz_ma1*(time+tShift_ma1))
                     end if

                     if ( ellipticity_icb /= 0.0_cp ) then
                        rhs1(n_r_max,2*lm-1,threadid)=ellip_fac_icb/real(l1*(l1+1),kind=cp) &
                        &                             *cos(omegaOsz_ic1*(time+tShift_ic1))
                        rhs1(n_r_max,2*lm,threadid)  =ellip_fac_icb/real(l1*(l1+1),kind=cp) &
                        &                             *sin(omegaOsz_ic1*(time+tShift_ic1))
                     end if
                  end if

                  do nR=2,n_r_max-1
                     !-- dp and ds used as work arrays here
                     rhs1(nR,2*lm-1,threadid)          = real(work_LMloc(lm1,nR))
                     rhs1(nR,2*lm,threadid)            =aimag(work_LMloc(lm1,nR))
                     rhs1(nR+n_r_max,2*lm-1,threadid)  = real(dp(lm1,nR))
                     rhs1(nR+n_r_max,2*lm,threadid)    =aimag(dp(lm1,nR))
                     rhs1(nR+2*n_r_max,2*lm-1,threadid)= real(ds(lm1,nR))
                     rhs1(nR+2*n_r_max,2*lm,threadid)  =aimag(ds(lm1,nR))
                  end do

                  rhs1(:,2*lm-1,threadid)=rhs1(:,2*lm-1,threadid)*wpsMat_fac(:,1,nLMB2)
                  rhs1(:,2*lm,threadid)  =rhs1(:,2*lm,threadid)*wpsMat_fac(:,1,nLMB2)
               end do

               call solve_mat(wpsMat(:,:,nLMB2),3*n_r_max,3*n_r_max,                &
                    &         wpsPivot(:,nLMB2),rhs1(:,2*(lmB0+1)-1:2*(lm-1),threadid),&
                    &         2*(lm-1-lmB0))

               do lm=lmB0+1,min(iChunk*chunksize,sizeLMB2(nLMB2,nLMB))
                  lm1=lm22lm(lm,nLMB2,nLMB)
                  m1 =lm22m(lm,nLMB2,nLMB)

                  rhs1(:,2*lm-1,threadid)=rhs1(:,2*lm-1,threadid)*wpsMat_fac(:,2,nLMB2)
                  rhs1(:,2*lm,threadid)  =rhs1(:,2*lm,threadid)*wpsMat_fac(:,2,nLMB2)

                  if ( m1 > 0 ) then
                     do n_r_out=1,rscheme_oc%n_max
                        w(lm1,n_r_out)=cmplx(rhs1(n_r_out,2*lm-1,threadid), &
                        &                    rhs1(n_r_out,2*lm,threadid),cp)
                        p(lm1,n_r_out)=cmplx(rhs1(n_r_max+n_r_out,2*lm-1,threadid),&
                        &                    rhs1(n_r_max+n_r_out,2*lm,threadid),cp)
                        s(lm1,n_r_out)=cmplx(rhs1(2*n_r_max+n_r_out,2*lm-1,  &
                        &                    threadid),rhs1(2*n_r_max+n_r_out,&
                        &                    2*lm,threadid),cp)
                     end do
                  else
                     do n_r_out=1,rscheme_oc%n_max
                        w(lm1,n_r_out)= cmplx(rhs1(n_r_out,2*lm-1,threadid), &
                        &                     0.0_cp,kind=cp)
                        p(lm1,n_r_out)= cmplx(rhs1(n_r_max+n_r_out,2*lm-1,threadid), &
                        &                     0.0_cp,kind=cp)
                        s(lm1,n_r_out)= cmplx(rhs1(2*n_r_max+n_r_out,2*lm-1,threadid), &
                        &                     0.0_cp,kind=cp)
                     end do
                  end if
               end do
               !$omp end task
            end do
         end if
         !$omp taskwait
         !$omp end task
      end do   ! end of loop over l1 subblocks
      !$omp end single
      !$omp taskwait
      !$omp single
      call solve_counter%stop_count()
      !$omp end single
#endif

      !-- set cheb modes > rscheme_oc%n_max to zero (dealiazing)
#ifdef WITH_OMP_GPU
      !$omp target
#elif WITH_ACC_GPU
      !$acc kernels
#else
      !$omp do private(n_r_out,lm1) collapse(2)
#endif
      do n_r_out=rscheme_oc%n_max+1,n_r_max
         do lm1=llm,ulm
            w(lm1,n_r_out)=zero
            p(lm1,n_r_out)=zero
            s(lm1,n_r_out)=zero
         end do
      end do
#ifdef WITH_OMP_GPU
      !$omp end target
#elif WITH_ACC_GPU
      !$acc end kernels
#else
      !$omp end do
      !$omp end parallel
#endif

      !-- Roll the arrays before filling again the first block
      call tscheme%rotate_imex(dwdt)
      call tscheme%rotate_imex(dpdt)
      call tscheme%rotate_imex(dsdt)

      if ( tscheme%istage == tscheme%nstages ) then
         call get_single_rhs_imp(s, ds, w, dw, ddw, p, dp, dsdt, dwdt, dpdt, &
              &                  tscheme, 1, tscheme%l_imp_calc_rhs(1),      &
              &                  lRmsNext, l_in_cheb_space=.true.)
      else
         call get_single_rhs_imp(s, ds, w, dw, ddw, p, dp, dsdt, dwdt, dpdt, &
              &                  tscheme, tscheme%istage+1,                  &
              &                  tscheme%l_imp_calc_rhs(tscheme%istage+1),   &
              &                  lRmsNext, l_in_cheb_space=.true.)
      end if

   end subroutine updateWPS
!------------------------------------------------------------------------------
   subroutine finish_exp_smat(dVSrLM, ds_exp_last)

      complex(cp), intent(inout) :: dVSrLM(llm:ulm,n_r_max)

      !-- Output variables
      complex(cp), intent(inout) :: ds_exp_last(llm:ulm,n_r_max)

      !-- Local variables
      integer :: n_r, start_lm, stop_lm, lm, l

#ifdef USE_GPU
      start_lm=llm; stop_lm=ulm
      call get_dr( dVSrLM, work_LMloc, ulm-llm+1, start_lm-llm+1,  &
           &       stop_lm-llm+1, n_r_max, rscheme_oc, .true., .true., .true. )
#ifdef WITH_OMP_GPU
      !$omp target teams distribute parallel do collapse(2)
#elif WITH_ACC_GPU
      !$acc parallel loop collapse(2)
#endif
#else
      !$omp parallel default(shared) private(start_lm, stop_lm)
      start_lm=llm; stop_lm=ulm
      call get_openmp_blocks(start_lm,stop_lm)
      call get_dr( dVSrLM, work_LMloc, ulm-llm+1, start_lm-llm+1,  &
           &       stop_lm-llm+1, n_r_max, rscheme_oc, nocopy=.true. )
      !$omp barrier
      !$omp do private(lm,l)
#endif
      do n_r=1,n_r_max
         do lm=llm,ulm
            l=lo_map%lm2l(lm)
            if ( l <= l_R(n_r) ) then
               ds_exp_last(lm,n_r)=orho1(n_r)*(ds_exp_last(lm,n_r)-   &
               &                      or2(n_r)*work_LMloc(lm,n_r))
            end if
         end do
      end do
#ifdef WITH_OMP_GPU
      !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc end parallel
#else
      !$omp end do
      !$omp end parallel
#endif

   end subroutine finish_exp_smat
!------------------------------------------------------------------------------
   subroutine finish_exp_smat_Rdist(dVSrLM, ds_exp_last)

      complex(cp), intent(inout) :: dVSrLM(lm_max,nRstart:nRstop)

      !-- Output variables
      complex(cp), intent(inout) :: ds_exp_last(lm_max,nRstart:nRstop)

      !-- Local variables
      complex(cp), allocatable :: work_Rloc(:,:)
      integer :: n_r, lm, start_lm, stop_lm, l

      allocate(work_Rloc(lm_max,nRstart:nRstop))
      work_Rloc = zero
#ifdef WITH_OMP_GPU
      !$omp target enter data map(alloc: work_Rloc)
      !$omp target update to(work_Rloc)
#elif WITH_ACC_GPU
      !$acc enter data create(work_Rloc)
      !$acc kernels
      work_Rloc = zero
      !$acc end kernels
#endif

      call get_dr_Rloc(dVSrLM, work_Rloc, lm_max, nRstart, nRstop, n_r_max, &
           &           rscheme_oc)

#ifdef USE_GPU
      start_lm=1; stop_lm=lm_max
#ifdef WITH_OMP_GPU
      !$omp target teams distribute parallel do collapse(2)
#elif WITH_ACC_GPU
      !$acc parallel loop collapse(2)
#endif
#else
      !$omp parallel default(shared) private(n_r, lm, start_lm, stop_lm, l)
      start_lm=1; stop_lm=lm_max
      call get_openmp_blocks(start_lm, stop_lm)
      !$omp barrier
#endif
      do n_r=nRstart,nRstop
         do lm=start_lm,stop_lm
            l=st_map%lm2l(lm)
            if ( l <= l_R(n_r) ) then
               ds_exp_last(lm,n_r)=orho1(n_r)*(ds_exp_last(lm,n_r) - &
               &                        or2(n_r)*work_Rloc(lm,n_r))
            end if
         end do
      end do
#ifdef WITH_OMP_GPU
      !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc end parallel
#else
      !$omp end parallel
#endif


#ifdef WITH_OMP_GPU
      !$omp target exit data map(delete: work_Rloc)
#elif WITH_ACC_GPU
      !$acc exit data delete(work_Rloc)
#endif
      deallocate(work_Rloc)

   end subroutine finish_exp_smat_Rdist
!------------------------------------------------------------------------------
   subroutine assemble_single(s, ds, w, dw, ddw, dsdt, dwdt, dpdt, tscheme, lRmsNext)
      !
      ! This routine is used to assemble the solution in case IMEX RK with
      ! an assembly stage are used
      !

      !-- Input variables
      class(type_tscheme), intent(in) :: tscheme
      logical,             intent(in) :: lRmsNext

      !-- Output variables
      type(type_tarray), intent(inout) :: dsdt
      type(type_tarray), intent(inout) :: dwdt
      type(type_tarray), intent(inout) :: dpdt
      complex(cp),       intent(inout) :: s(llm:ulm,n_r_max)
      complex(cp),       intent(inout) :: w(llm:ulm,n_r_max)
      complex(cp),       intent(out) :: ds(llm:ulm,n_r_max)
      complex(cp),       intent(out) :: dw(llm:ulm,n_r_max)
      complex(cp),       intent(out) :: ddw(llm:ulm,n_r_max)

      !-- Local variables:
      complex(cp) :: Dif, Buo
      integer :: n_r, lm, l1, m1, start_lm,stop_lm, lmStart_00
      integer :: n_r_top, n_r_bot
      real(cp) :: dL, fac_bot, fac_top
      integer, pointer :: lm2l(:), lm2m(:)

      lm2l(1:lm_max) => lo_map%lm2l
      lm2m(1:lm_max) => lo_map%lm2m
      if ( m_min == 0 ) then
         lmStart_00=max(2,llm)
      else
         lmStart_00=llm
      end if

      if ( l_temperature_diff ) then
         call abortRun('Temperature diff + assembly stage not supported!')
      end if

      !-- First assemble and store in temporary arrays
      call tscheme%assemble_imex(ddw, dwdt)
      call tscheme%assemble_imex(work_LMloc, dpdt)
      call tscheme%assemble_imex(ds, dsdt)

#ifdef USE_GPU
      start_lm=llm; stop_lm=ulm
#else
      !$omp parallel default(shared)  private(start_lm, stop_lm)
      start_lm=llm; stop_lm=ulm
      call get_openmp_blocks(start_lm,stop_lm)
#endif

      !-- Now get the fields from the assembly
#ifdef WITH_OMP_GPU
      !$omp target teams distribute parallel do collapse(2)
#elif WITH_ACC_GPU
      !$acc parallel loop collapse(2)
#else
      !$omp do private(n_r,lm,l1,m1,dL)
#endif
      do n_r=2,n_r_max-1
         do lm=llm,ulm
            l1 = lm2l(lm)
            m1 = lm2m(lm)
            dL = real(l1*(l1+1),cp)
            if ( m1 == 0 ) then
               if ( l1 > 0 ) then
                  w(lm,n_r) = r(n_r)*r(n_r)/dL*cmplx(real(ddw(lm,n_r)),0.0_cp,cp)
                  dw(lm,n_r)=-r(n_r)*r(n_r)/dL*cmplx(real(work_LMloc(lm,n_r)),0.0_cp,cp)
               end if
               s(lm,n_r) = cmplx(real(ds(lm,n_r)),0.0_cp,cp)
            else
               if ( l1 > 0 ) then
                  w(lm,n_r) = r(n_r)*r(n_r)/dL*ddw(lm,n_r)
                  dw(lm,n_r)=-r(n_r)*r(n_r)/dL*work_LMloc(lm,n_r)
               end if
               s(lm,n_r) = ds(lm,n_r)
            end if
         end do
      end do
#ifdef WITH_OMP_GPU
      !$omp end target teams distribute parallel do
      !$omp target update from(s, dw) !-- Need for robin_bc
#elif WITH_ACC_GPU
      !$acc end parallel
      !$acc update self(s, dw)
#else
      !$omp end do
#endif

#ifdef USE_GPU
      !$omp parallel default(shared)
#endif

      !-- Get the entropy boundary points using Canuto (1986) approach
      if ( l_full_sphere) then
         if ( ktops == 1 ) then ! Fixed entropy at the outer boundary
            !$omp do private(lm,l1,m1)
            do lm=llm,ulm
               l1 = lm2l(lm)
               m1 = lm2m(lm)
               if ( l1 == 0 ) then
                  call rscheme_oc%robin_bc(0.0_cp, one, tops(l1,m1), one, 0.0_cp, &
                       &                   bots(l1,m1), s(lm,:))
               else
                  call rscheme_oc%robin_bc(0.0_cp, one, tops(l1,m1), 0.0_cp, one, &
                       &                   bots(l1,m1), s(lm,:))
               end if
            end do
            !$omp end do
         else ! Fixed flux at the outer boundary
            !$omp do private(lm,l1,m1)
            do lm=llm,ulm
               l1 = lm2l(lm)
               m1 = lm2m(lm)
               if ( l1 == 0 ) then
                  call rscheme_oc%robin_bc(one, 0.0_cp, tops(l1,m1), one, 0.0_cp, &
                       &                   bots(l1,m1), s(lm,:))
               else
                  call rscheme_oc%robin_bc(one, 0.0_cp, tops(l1,m1), 0.0_cp, one, &
                       &                   bots(l1,m1), s(lm,:))
               end if
            end do
            !$omp end do
         end if
      else ! Spherical shell
         !-- Boundary conditions
         if ( ktops==1 .and. kbots==1 ) then ! Dirichlet on both sides
            !$omp do private(lm,l1,m1)
            do lm=llm,ulm
               l1 = lm2l(lm)
               m1 = lm2m(lm)
               call rscheme_oc%robin_bc(0.0_cp, one, tops(l1,m1), 0.0_cp, one, &
                    &                   bots(l1,m1), s(lm,:))
            end do
            !$omp end do
         else if ( ktops==1 .and. kbots /= 1 ) then ! Dirichlet: top and Neumann: bot
            !$omp do private(lm,l1,m1)
            do lm=llm,ulm
               l1 = lm2l(lm)
               m1 = lm2m(lm)
               call rscheme_oc%robin_bc(0.0_cp, one, tops(l1,m1), one, 0.0_cp, &
                    &                   bots(l1,m1), s(lm,:))
            end do
            !$omp end do
         else if ( kbots==1 .and. ktops /= 1 ) then ! Dirichlet: bot and Neumann: top
            !$omp do private(lm,l1,m1)
            do lm=llm,ulm
               l1 = lm2l(lm)
               m1 = lm2m(lm)
               call rscheme_oc%robin_bc(one, 0.0_cp, tops(l1,m1), 0.0_cp, one, &
                    &                   bots(l1,m1), s(lm,:))
            end do
            !$omp end do
         else if ( kbots /=1 .and. kbots /= 1 ) then ! Neumann on both sides
            !$omp do private(lm,l1,m1)
            do lm=llm,ulm
               l1 = lm2l(lm)
               m1 = lm2m(lm)
               call rscheme_oc%robin_bc(one, 0.0_cp, tops(l1,m1), one, 0.0_cp, &
                    &                   bots(l1,m1), s(lm,:))
            end do
            !$omp end do
         end if
      end if

      !-- Boundary conditions for the poloidal
      !-- Non-penetration: u_r=0 -> w_lm=0 on both boundaries
      !$omp do
      do lm=lmStart_00,ulm
         w(lm,1)      =zero
         w(lm,n_r_max)=zero
      end do
      !$omp end do

      !-- Other boundary condition: stress-free or rigid
      if ( l_full_sphere ) then
         if ( ktopv == 1 ) then ! Stress-free
            fac_top=-two*or1(1)-beta(1)
            !$omp do private(lm,l1)
            do lm=lmStart_00,ulm
               l1 = lm2l(lm)
               if ( l1 == 1 ) then
                  call rscheme_oc%robin_bc(one, fac_top, zero, 0.0_cp, one, zero, dw(lm,:))
               else
                  call rscheme_oc%robin_bc(one, fac_top, zero, one, 0.0_cp, zero, dw(lm,:))
               end if
            end do
            !$omp end do
         else
            !$omp do private(lm,l1)
            do lm=lmStart_00,ulm
               l1 = lm2l(lm)
               if ( l1 == 1 ) then
                  dw(lm,1)      =zero
                  dw(lm,n_r_max)=zero
               else
                  call rscheme_oc%robin_bc(0.0_cp, one, zero, one, 0.0_cp, zero, dw(lm,:))
               end if
            end do
            !$omp end do
         end if
      else ! Spherical shell
         if ( ktopv /= 1 .and. kbotv /= 1 ) then ! Rigid at both boundaries
            !$omp do
            do lm=lmStart_00,ulm
               dw(lm,1)      =zero
               dw(lm,n_r_max)=zero
            end do
            !$omp end do
         else if ( ktopv /= 1 .and. kbotv == 1 ) then ! Rigid top/Stress-free bottom
            fac_bot=-two*or1(n_r_max)-beta(n_r_max)
            !$omp do
            do lm=lmStart_00,ulm
               call rscheme_oc%robin_bc(0.0_cp, one, zero, one, fac_bot, zero, dw(lm,:))
            end do
            !$omp end do
         else if ( ktopv == 1 .and. kbotv /= 1 ) then ! Rigid bottom/Stress-free top
            fac_top=-two*or1(1)-beta(1)
            !$omp do
            do lm=lmStart_00,ulm
               call rscheme_oc%robin_bc(one, fac_top, zero, 0.0_cp, one, zero, dw(lm,:))
            end do
            !$omp end do
         else if ( ktopv == 1 .and. kbotv == 1 ) then ! Stress-free at both boundaries
            fac_bot=-two*or1(n_r_max)-beta(n_r_max)
            fac_top=-two*or1(1)-beta(1)
            !$omp do
            do lm=lmStart_00,ulm
               call rscheme_oc%robin_bc(one, fac_top, zero, one, fac_bot, zero, dw(lm,:))
            end do
            !$omp end do
         end if
      end if

#ifdef USE_GPU
      !$omp end parallel
#endif

#ifdef USE_GPU
#ifdef WITH_OMP_GPU
      !$omp target update to(s, dw) !-- Need after robin_bc
#elif WITH_ACC_GPU
      !$acc update device(s, dw)
#endif
      call dct_counter%start_count()
      call get_ddr(s, ds, workB, ulm-llm+1, start_lm-llm+1, stop_lm-llm+1, &
           &       n_r_max, rscheme_oc)
      call get_ddr( dw, ddw, work_LMloc, ulm-llm+1, start_lm-llm+1, &
           &         stop_lm-llm+1, n_r_max, rscheme_oc)
      call dct_counter%stop_count()
#else
      !$omp single
      call dct_counter%start_count()
      !$omp end single
      call get_ddr(s, ds, workB, ulm-llm+1, start_lm-llm+1, stop_lm-llm+1, &
           &       n_r_max, rscheme_oc)
      call get_ddr( dw, ddw, work_LMloc, ulm-llm+1, start_lm-llm+1, &
           &         stop_lm-llm+1, n_r_max, rscheme_oc)
      !$omp barrier
      !$omp single
      call dct_counter%stop_count()
      !$omp end single
#endif

#ifdef WITH_OMP_GPU
      !$omp target teams distribute parallel do collapse(2)
#elif WITH_ACC_GPU
      !$acc parallel loop collapse(2)
#else
      !$omp do private(n_r,lm,l1,dL)
#endif
      do n_r=2,n_r_max-1
         do lm=llm,ulm
            l1 = lm2l(lm)
            dL = real(l1*(l1+1),cp)
            dsdt%old(lm,n_r,1)= s(lm,n_r)
            dwdt%old(lm,n_r,1)= dL*or2(n_r)*w(lm,n_r)
            dpdt%old(lm,n_r,1)=-dL*or2(n_r)*dw(lm,n_r)
         end do
      end do
#ifdef WITH_OMP_GPU
      !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc end parallel
#else
      !$omp end do
#endif

      if ( tscheme%l_imp_calc_rhs(1) .or. lRmsNext ) then

         if ( lRmsNext ) then
            n_r_top=n_r_cmb
            n_r_bot=n_r_icb
         else
            n_r_top=n_r_cmb+1
            n_r_bot=n_r_icb-1
         end if

#ifdef WITH_OMP_GPU
         !$omp target teams distribute parallel do private(l1,m1,Dif,Buo,dL)
#elif WITH_ACC_GPU
         !$acc parallel loop private(l1,m1,Dif,Buo,dL)
#else
         !$omp do private(n_r,lm,l1,m1,Dif,Buo,dL)
#endif
         do n_r=n_r_top,n_r_bot
            do lm=llm,ulm
               l1=lm2l(lm)
               m1=lm2m(lm)
               dL = real(l1*(l1+1),cp)

               Dif = hdif_V(l1)*dL*or2(n_r)*visc(n_r) *  (    ddw(lm,n_r) &
               &    +(two*dLvisc(n_r)-third*beta(n_r))*        dw(lm,n_r) &
               &    -( dL*or2(n_r)+four*third*( dbeta(n_r)+dLvisc(n_r)*   &
               &       beta(n_r)+(three*dLvisc(n_r)+beta(n_r))*or1(n_r)))*&
               &                                                w(lm,n_r) )
               Buo = BuoFac*rho0(n_r)*rgrav(n_r)*s(lm,n_r)
               dwdt%impl(lm,n_r,1)=Buo+Dif
               dpdt%impl(lm,n_r,1)=       hdif_V(l1)* visc(n_r)*dL*or2(n_r) &
               &                                   * ( -work_LMloc(lm,n_r)  &
               &                     + (beta(n_r)-dLvisc(n_r))*ddw(lm,n_r)  &
               &        + ( dL*or2(n_r)+dLvisc(n_r)*beta(n_r)+ dbeta(n_r)   &
               &                   + two*(dLvisc(n_r)+beta(n_r))*or1(n_r)   &
               &                                            ) * dw(lm,n_r)  &
               &        - dL*or2(n_r)*( two*or1(n_r)+two*third*beta(n_r)    &
               &                      +dLvisc(n_r) )   *         w(lm,n_r) )
               dsdt%impl(lm,n_r,1)=               opr*hdif_S(l1)*kappa(n_r)*&
               &        ( workB(lm,n_r) + (beta(n_r)+dLtemp0(n_r)+          &
               &            two*or1(n_r) + dLkappa(n_r) )  * ds(lm,n_r)     &
               &                 - dL*or2(n_r) * s(lm,n_r) ) -dL*or2(n_r)   &
               &              *orho1(n_r)*dentropy0(n_r)*        w(lm,n_r)

               if ( lRmsNext .and. l1 > 0 ) then
                  DifPol2hInt(l1,n_r)=DifPol2hInt(l1,n_r)+r(n_r)**2*cc2real(Dif,m1)
                  DifPolLMr(lm,n_r)  =r(n_r)**2/dL * Dif
               end if

            end do
         end do
#ifdef WITH_OMP_GPU
         !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
         !$acc end parallel
#else
         !$omp end do
#endif
      end if

#ifndef USE_GPU
      !$omp end parallel
#endif

   end subroutine assemble_single
!------------------------------------------------------------------------------
   subroutine get_single_rhs_imp(s, ds, w, dw, ddw, p, dp, dsdt, dwdt, dpdt, &
              &                  tscheme, istage, l_calc_lin, lRmsNext,      &
              &                  l_in_cheb_space)

      !-- Input variables
      integer,             intent(in) :: istage
      class(type_tscheme), intent(in) :: tscheme
      logical,             intent(in) :: l_calc_lin
      logical,             intent(in) :: lRmsNext
      logical, optional,   intent(in) :: l_in_cheb_space

      !-- Output variables
      type(type_tarray), intent(inout) :: dsdt
      type(type_tarray), intent(inout) :: dwdt
      type(type_tarray), intent(inout) :: dpdt
      complex(cp),       intent(inout) :: s(llm:ulm,n_r_max)
      complex(cp),       intent(inout) :: w(llm:ulm,n_r_max)
      complex(cp),       intent(inout) :: p(llm:ulm,n_r_max)
      complex(cp),       intent(out) :: ds(llm:ulm,n_r_max)
      complex(cp),       intent(out) :: dp(llm:ulm,n_r_max)
      complex(cp),       intent(out) :: dw(llm:ulm,n_r_max)
      complex(cp),       intent(out) :: ddw(llm:ulm,n_r_max)

      !-- Local variables
      complex(cp) :: Pre, Buo, Dif
      logical :: l_in_cheb
      real(cp) :: dL
      integer :: n_r_top, n_r_bot, l1, m1
      integer :: n_r, lm, start_lm, stop_lm
      integer, pointer :: lm2l(:),lm2m(:)

      if ( present(l_in_cheb_space) ) then
         l_in_cheb = l_in_cheb_space
      else
         l_in_cheb = .false.
      end if

      lm2l(1:lm_max) => lo_map%lm2l
      lm2m(1:lm_max) => lo_map%lm2m

#ifdef USE_GPU
      start_lm=llm; stop_lm=ulm
      call dct_counter%start_count()
#else
      !$omp parallel default(shared)  private(start_lm, stop_lm)
      start_lm=llm; stop_lm=ulm
      call get_openmp_blocks(start_lm,stop_lm)

      !$omp single
      call dct_counter%start_count()
      !$omp end single
#endif

#ifdef USE_GPU
      call get_ddr( s, ds, workB, ulm-llm+1, start_lm-llm+1, stop_lm-llm+1, &
           &        n_r_max, rscheme_oc, l_dct_in=.not. l_in_cheb)
      if ( l_in_cheb ) call rscheme_oc%costf1(s,ulm-llm+1,start_lm-llm+1, &
                            &                 stop_lm-llm+1,.true.)
      call get_dddr( w, dw, ddw, work_LMloc, ulm-llm+1, start_lm-llm+1, &
           &         stop_lm-llm+1, n_r_max, rscheme_oc,                &
           &         l_dct_in=.not. l_in_cheb)
      if ( l_in_cheb ) call rscheme_oc%costf1(w,ulm-llm+1,start_lm-llm+1, &
                            &                 stop_lm-llm+1,.true.)
      call get_ddr( p, dp, workC, ulm-llm+1, start_lm-llm+1, stop_lm-llm+1, &
           &       n_r_max, rscheme_oc, l_dct_in=.not. l_in_cheb)
      if ( l_in_cheb ) call rscheme_oc%costf1(p,ulm-llm+1,start_lm-llm+1, &
                            &                 stop_lm-llm+1,.true.)
#else
      call get_ddr( s, ds, workB, ulm-llm+1, start_lm-llm+1, stop_lm-llm+1, &
           &        n_r_max, rscheme_oc, l_dct_in=.not. l_in_cheb)
      if ( l_in_cheb ) call rscheme_oc%costf1(s,ulm-llm+1,start_lm-llm+1, &
                            &                 stop_lm-llm+1)
      call get_dddr( w, dw, ddw, work_LMloc, ulm-llm+1, start_lm-llm+1, &
           &         stop_lm-llm+1, n_r_max, rscheme_oc,                &
           &         l_dct_in=.not. l_in_cheb)
      if ( l_in_cheb ) call rscheme_oc%costf1(w,ulm-llm+1,start_lm-llm+1, &
                            &                 stop_lm-llm+1)
      call get_ddr( p, dp, workC, ulm-llm+1, start_lm-llm+1, stop_lm-llm+1, &
           &       n_r_max, rscheme_oc, l_dct_in=.not. l_in_cheb)
      if ( l_in_cheb ) call rscheme_oc%costf1(p,ulm-llm+1,start_lm-llm+1, &
                            &                 stop_lm-llm+1)
#endif

#ifdef USE_GPU
      call dct_counter%stop_count()
#else
      !$omp barrier
      !$omp single
      call dct_counter%stop_count()
      !$omp end single
#endif

      if ( istage == 1 ) then
#ifdef WITH_OMP_GPU
         !$omp target teams distribute parallel do collapse(2)
#elif WITH_ACC_GPU
         !$acc parallel loop collapse(2)
#else
         !$omp do private(n_r,lm,l1,dL)
#endif
         do n_r=2,n_r_max-1
            do lm=llm,ulm
               l1 = lm2l(lm)
               dL = real(l1*(l1+1),cp)
               dsdt%old(lm,n_r,istage)= s(lm,n_r)
               dwdt%old(lm,n_r,istage)= dL*or2(n_r)*w(lm,n_r)
               dpdt%old(lm,n_r,istage)=-dL*or2(n_r)*dw(lm,n_r)
            end do
         end do
#ifdef WITH_OMP_GPU
         !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
         !$acc end parallel
#else
         !$omp end do
#endif
      end if

      if ( l_calc_lin .or. (tscheme%istage==tscheme%nstages .and. lRmsNext)) then

         if ( lRmsNext ) then
            n_r_top=n_r_cmb
            n_r_bot=n_r_icb
         else
            n_r_top=n_r_cmb+1
            n_r_bot=n_r_icb-1
         end if

         !-- Calculate explicit time step part:
         if ( l_temperature_diff ) then
#ifdef WITH_OMP_GPU
            !$omp target teams distribute parallel do private(l1,m1,Dif,Pre,Buo,dL)
#elif WITH_ACC_GPU
            !$acc parallel loop private(l1,m1,Dif,Pre,Buo,dL)
#else
            !$omp do private(n_r,lm,l1,m1,Dif,Pre,Buo,dL)
#endif
            do n_r=n_r_top,n_r_bot
               do lm=llm,ulm
                  l1=lm2l(lm)
                  m1=lm2m(lm)
                  dL = real(l1*(l1+1),cp)

                  Dif = hdif_V(l1)*dL*or2(n_r)*visc(n_r) *  (    ddw(lm,n_r) &
                  &    +(two*dLvisc(n_r)-third*beta(n_r))*        dw(lm,n_r) &
                  &    -( dL*or2(n_r)+four*third* (dbeta(n_r)+dLvisc(n_r)*   &
                  &      beta(n_r)+(three*dLvisc(n_r)+beta(n_r))*or1(n_r)))* &
                  &                                                w(lm,n_r) )
                  Pre = -dp(lm,n_r)+beta(n_r)*p(lm,n_r)
                  Buo = BuoFac*rho0(n_r)*rgrav(n_r)*s(lm,n_r)
                  dwdt%impl(lm,n_r,istage)=Pre+Buo+Dif
                  dpdt%impl(lm,n_r,istage)=               dL*or2(n_r)*p(lm,n_r)  &
                  &           + hdif_V(l1)*visc(n_r)*dL*or2(n_r)                 &
                  &                                     * ( -work_LMloc(lm,n_r)  &
                  &                   + (beta(n_r)-dLvisc(n_r))    *ddw(lm,n_r)  &
                  &           + ( dL*or2(n_r)+dLvisc(n_r)*beta(n_r)+dbeta(n_r)   &
                  &               +two*(dLvisc(n_r)+beta(n_r))*or1(n_r) ) *      &
                  &                                                  dw(lm,n_r)  &
                  &           - dL*or2(n_r)*( two*or1(n_r)+two*third*beta(n_r)   &
                  &                      +dLvisc(n_r) )   *           w(lm,n_r) )
                  dsdt%impl(lm,n_r,istage)=opr*hdif_S(l1)* kappa(n_r)*(          &
                  &                                               workB(lm,n_r)  &
                  &          + ( beta(n_r)+two*dLtemp0(n_r)+two*or1(n_r)+        &
                  &              dLkappa(n_r) )                    * ds(lm,n_r)  &
                  &          + ( ddLtemp0(n_r)+ dLtemp0(n_r)*( two*or1(n_r)+     &
                  &              dLkappa(n_r)+dLtemp0(n_r)+beta(n_r))-dL*        &
                  &              or2(n_r) ) *                         s(lm,n_r)  &
                  &          +  alpha0(n_r)*orho1(n_r)*ViscHeatFac*ThExpNb*(     &
                  &                                               workC(lm,n_r)  &
                  &          +  ( dLkappa(n_r)+two*(dLtemp0(n_r)+dLalpha0(n_r))  &
                  &               +two*or1(n_r)-beta(n_r) ) *        dp(lm,n_r)  &
                  &          +  ( (dLkappa(n_r)+dLtemp0(n_r)+dLalpha0(n_r)+      &
                  &               two*or1(n_r))*(dLalpha0(n_r)+dLtemp0(n_r)-     &
                  &               beta(n_r))+ddLtemp0(n_r)+ddLalpha0(n_r)-       &
                  &               dbeta(n_r)-dL*or2(n_r) )*           p(lm,n_r)))&
                  &          - dL*or2(n_r)*orho1(n_r)*dentropy0(n_r)* w(lm,n_r)

                  if ( lRmsNext .and. l1 > 0 ) then
                     DifPol2hInt(l1,n_r)=DifPol2hInt(l1,n_r)+r(n_r)**2*cc2real(Dif,m1)
                     DifPolLMr(lm,n_r)  =r(n_r)**2/dL * Dif
                  end if
               end do
            end do
#ifdef WITH_OMP_GPU
            !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
            !$acc end parallel
#else
            !$omp end do
#endif

         else ! entropy diffusion

#ifdef WITH_OMP_GPU
            !$omp target teams distribute parallel do private(l1,m1,Dif,Pre,Buo,dL)
#elif WITH_ACC_GPU
            !$acc parallel loop private(l1,m1,Dif,Pre,Buo,dL)
#else
            !$omp do private(n_r,lm,l1,m1,Dif,Pre,Buo,dL)
#endif
            do n_r=n_r_top,n_r_bot
               do lm=llm,ulm
                  l1=lm2l(lm)
                  m1=lm2m(lm)
                  dL = real(l1*(l1+1),cp)

                  Dif = hdif_V(l1)*dL*or2(n_r)*visc(n_r) *  (    ddw(lm,n_r) &
                  &    +(two*dLvisc(n_r)-third*beta(n_r))*        dw(lm,n_r) &
                  &    -( dL*or2(n_r)+four*third*( dbeta(n_r)+dLvisc(n_r)*   &
                  &       beta(n_r)+(three*dLvisc(n_r)+beta(n_r))*or1(n_r)))*&
                  &                                                w(lm,n_r) )
                  Pre = -dp(lm,n_r)+beta(n_r)*p(lm,n_r)
                  Buo = BuoFac*rho0(n_r)*rgrav(n_r)*s(lm,n_r)
                  dwdt%impl(lm,n_r,istage)=Pre+Buo+Dif
                  dpdt%impl(lm,n_r,istage)=               dL*or2(n_r)*p(lm,n_r)&
                  &                        + hdif_V(l1)* visc(n_r)*dL*or2(n_r) &
                  &                                   * ( -work_LMloc(lm,n_r)  &
                  &                     + (beta(n_r)-dLvisc(n_r))*ddw(lm,n_r)  &
                  &        + ( dL*or2(n_r)+dLvisc(n_r)*beta(n_r)+ dbeta(n_r)   &
                  &                   + two*(dLvisc(n_r)+beta(n_r))*or1(n_r)   &
                  &                                            ) * dw(lm,n_r)  &
                  &        - dL*or2(n_r)*( two*or1(n_r)+two*third*beta(n_r)    &
                  &                      +dLvisc(n_r) )   *         w(lm,n_r) )
                  dsdt%impl(lm,n_r,istage)=          opr*hdif_S(l1)*kappa(n_r)*&
                  &        ( workB(lm,n_r) + (beta(n_r)+dLtemp0(n_r)+          &
                  &            two*or1(n_r) + dLkappa(n_r) )  * ds(lm,n_r)     &
                  &                 - dL*or2(n_r) * s(lm,n_r) ) -dL*or2(n_r)   &
                  &              *orho1(n_r)*dentropy0(n_r)*        w(lm,n_r)

                  if ( lRmsNext .and. l1 > 0 ) then
                     DifPol2hInt(l1,n_r)=DifPol2hInt(l1,n_r)+r(n_r)**2*cc2real(Dif,m1)
                     DifPolLMr(lm,n_r)  =r(n_r)**2/dL * Dif
                  end if

               end do
            end do
#ifdef WITH_OMP_GPU
            !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
            !$acc end parallel
#else
            !$omp end do
#endif
         end if

      end if

#ifndef USE_GPU
      !$omp end parallel
#endif

   end subroutine get_single_rhs_imp
!------------------------------------------------------------------------------
   subroutine get_wpsMat(tscheme,l,hdif_vel,hdif_s,wpsMat,wpsPivot,wpsMat_fac)
      !
      !  Purpose of this subroutine is to contruct the time step matrix
      !  wpmat  for the NS equation.
      !

      !-- Input variables:
      class(type_tscheme), intent(in) :: tscheme
      real(cp),            intent(in) :: hdif_vel
      real(cp),            intent(in) :: hdif_s
      integer,             intent(in) :: l

      !-- Output variables:
      real(cp), intent(out) :: wpsMat(3*n_r_max,3*n_r_max)
      real(cp), intent(out) :: wpsMat_fac(3*n_r_max,2)
      integer,  intent(out) :: wpsPivot(3*n_r_max)

      !-- local variables:
      integer :: nR,nR_out,nR_p,nR_s,nR_out_p,nR_out_s,info
      real(cp) :: dLh
      real(cp) :: wimp_lin

      dLh =real(l*(l+1),kind=cp)
      wimp_lin = tscheme%wimp_lin(1)

      !-- Now mode l>0

      !----- Boundary conditions, see above:
#ifdef WITH_OMP_GPU
      !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc parallel loop
#endif
      do nR_out=1,rscheme_oc%n_max
         nR_out_p=nR_out+n_r_max
         nR_out_s=nR_out+2*n_r_max

         wpsMat(1,nR_out)        =rscheme_oc%rnorm*rscheme_oc%rMat(1,nR_out)
         wpsMat(1,nR_out_p)      =0.0_cp
         wpsMat(1,nR_out_s)      =0.0_cp
         wpsMat(n_r_max,nR_out)  =rscheme_oc%rnorm*rscheme_oc%rMat(n_r_max,nR_out)
         wpsMat(n_r_max,nR_out_p)=0.0_cp
         wpsMat(n_r_max,nR_out_s)=0.0_cp

         if ( ktopv == 1 ) then  ! free slip !
            wpsMat(n_r_max+1,nR_out)=rscheme_oc%rnorm * (          &
            &                        rscheme_oc%d2rMat(1,nR_out) - &
            &    (two*or1(1)+beta(1))*rscheme_oc%drMat(1,nR_out) )
         else                    ! no slip, note exception for l=1,m=0
            wpsMat(n_r_max+1,nR_out)=rscheme_oc%rnorm*rscheme_oc%drMat(1,nR_out)
         end if
         wpsMat(n_r_max+1,nR_out_p)=0.0_cp
         wpsMat(n_r_max+1,nR_out_s)=0.0_cp

         if ( l_full_sphere ) then
            if ( l == 1 ) then
               wpsMat(2*n_r_max,nR_out)=rscheme_oc%rnorm* &
               &                        rscheme_oc%drMat(n_r_max,nR_out)
            else
               wpsMat(2*n_r_max,nR_out)=rscheme_oc%rnorm* &
               &                        rscheme_oc%d2rMat(n_r_max,nR_out)
            end if
         else
            if ( kbotv == 1 ) then  ! free slip !
               wpsMat(2*n_r_max,nR_out)=rscheme_oc%rnorm * (               &
               &                       rscheme_oc%d2rMat(n_r_max,nR_out) - &
               &                      (two*or1(n_r_max)+beta(n_r_max))*    &
               &                        rscheme_oc%drMat(n_r_max,nR_out) )
            else                 ! no slip, note exception for l=1,m=0
               wpsMat(2*n_r_max,nR_out)=rscheme_oc%rnorm* &
               &                        rscheme_oc%drMat(n_r_max,nR_out)
            end if
         end if
         wpsMat(2*n_r_max,nR_out_p)=0.0_cp
         wpsMat(2*n_r_max,nR_out_s)=0.0_cp

         if ( ktops == 1 ) then ! fixed entropy
            wpsMat(2*n_r_max+1,nR_out_s)=rscheme_oc%rnorm*rscheme_oc%rMat(1,nR_out)
            wpsMat(2*n_r_max+1,nR_out_p)=0.0_cp
         else if ( ktops == 2 ) then ! fixed entropy flux
            wpsMat(2*n_r_max+1,nR_out_s)=rscheme_oc%rnorm*rscheme_oc%drMat(1,nR_out)
            wpsMat(2*n_r_max+1,nR_out_p)=0.0_cp
         else if ( ktops == 3 ) then ! fixed temperature
            wpsMat(2*n_r_max+1,nR_out_s)=rscheme_oc%rnorm*temp0(1)*  &
            &                            rscheme_oc%rMat(1,nR_out)
            wpsMat(2*n_r_max+1,nR_out_p)=rscheme_oc%rnorm*orho1(1)*alpha0(1)* &
            &                            temp0(1)*ViscHeatFac*ThExpNb*        &
            &                            rscheme_oc%rMat(1,nR_out)
         else if ( ktops == 4 ) then ! fixed temperature flux
            wpsMat(2*n_r_max+1,nR_out_s)=rscheme_oc%rnorm*temp0(1)*(           &
            &                                      rscheme_oc%drMat(1,nR_out)+ &
            &                            dLtemp0(1)*rscheme_oc%rMat(1,nR_out) )
            wpsMat(2*n_r_max+1,nR_out_p)=rscheme_oc%rnorm*orho1(1)*alpha0(1)*     &
            &                           temp0(1)*ViscHeatFac*ThExpNb*(            &
            &                           rscheme_oc%drMat(1,nR_out)+(dLalpha0(1)+  &
            &                           dLtemp0(1)-beta(1))*rscheme_oc%rMat(1,nR_out) )
         end if
         wpsMat(2*n_r_max+1,nR_out)  =0.0_cp

         if ( l_full_sphere ) then
            wpsMat(3*n_r_max,nR_out_s)=rscheme_oc%rnorm* &
            &                          rscheme_oc%rMat(n_r_max,nR_out)
            wpsMat(3*n_r_max,nR_out_p)=0.0_cp
         else
            if ( kbots == 1 ) then ! fixed entropy
               wpsMat(3*n_r_max,nR_out_s)=rscheme_oc%rnorm*                &
               &                          rscheme_oc%rMat(n_r_max,nR_out)
               wpsMat(3*n_r_max,nR_out_p)=0.0_cp
            else if ( kbots == 2) then ! fixed entropy flux
               wpsMat(3*n_r_max,nR_out_s)=rscheme_oc%rnorm*                &
               &                          rscheme_oc%drMat(n_r_max,nR_out)
               wpsMat(3*n_r_max,nR_out_p)=0.0_cp
            else if ( kbots == 3) then ! fixed temperature
               wpsMat(3*n_r_max,nR_out_s)=rscheme_oc%rnorm*temp0(n_r_max)*      &
               &                          rscheme_oc%rMat(n_r_max,nR_out)
               wpsMat(3*n_r_max,nR_out_p)=rscheme_oc%rnorm*                     &
               &                          rscheme_oc%rMat(n_r_max,nR_out)*      &
               &                          orho1(n_r_max)*alpha0(n_r_max)*       &
               &                          temp0(n_r_max)*ViscHeatFac*ThExpNb
            else if ( kbots == 4) then ! fixed temperature flux
               wpsMat(3*n_r_max,nR_out_s)=rscheme_oc%rnorm*temp0(n_r_max)*(     &
               &                              rscheme_oc%drMat(n_r_max,nR_out)+ &
               &              dLtemp0(n_r_max)*rscheme_oc%rMat(n_r_max,nR_out) )
               wpsMat(3*n_r_max,nR_out_p)=rscheme_oc%rnorm*orho1(n_r_max)*      &
               &         alpha0(n_r_max)*temp0(n_r_max)*ViscHeatFac*ThExpNb*(   &
               &                           rscheme_oc%drMat(n_r_max,nR_out)+    &
               &         (dLalpha0(n_r_max)+dLtemp0(n_r_max)-                   &
               &             beta(n_r_max))*rscheme_oc%rMat(n_r_max,nR_out) )
            end if
         end if
         wpsMat(3*n_r_max,nR_out)  =0.0_cp


      end do   !  loop over nR_out
#ifdef WITH_OMP_GPU
      !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc end parallel
#endif

      if ( rscheme_oc%n_max < n_r_max ) then ! fill with zeros !
#ifdef WITH_OMP_GPU
         !$omp target !teams distribute parallel do
#elif WITH_ACC_GPU
         !$acc kernels
#endif
         do nR_out=rscheme_oc%n_max+1,n_r_max
            nR_out_p=nR_out+n_r_max
            nR_out_s=nR_out+2*n_r_max
            wpsMat(1,nR_out)            =0.0_cp
            wpsMat(n_r_max,nR_out)      =0.0_cp
            wpsMat(n_r_max+1,nR_out)    =0.0_cp
            wpsMat(2*n_r_max,nR_out)    =0.0_cp
            wpsMat(2*n_r_max+1,nR_out)  =0.0_cp
            wpsMat(3*n_r_max,nR_out)    =0.0_cp
            wpsMat(1,nR_out_p)          =0.0_cp
            wpsMat(n_r_max,nR_out_p)    =0.0_cp
            wpsMat(n_r_max+1,nR_out_p)  =0.0_cp
            wpsMat(2*n_r_max,nR_out_p)  =0.0_cp
            wpsMat(2*n_r_max+1,nR_out_p)=0.0_cp
            wpsMat(3*n_r_max,nR_out_p)  =0.0_cp
            wpsMat(1,nR_out_s)          =0.0_cp
            wpsMat(n_r_max,nR_out_s)    =0.0_cp
            wpsMat(n_r_max+1,nR_out_s)  =0.0_cp
            wpsMat(2*n_r_max,nR_out_s)  =0.0_cp
            wpsMat(2*n_r_max+1,nR_out_s)=0.0_cp
            wpsMat(3*n_r_max,nR_out_s)  =0.0_cp
         end do
#ifdef WITH_OMP_GPU
         !$omp end target !teams distribute parallel do
#elif WITH_ACC_GPU
         !$acc end kernels
#endif
      end if

      if ( l_temperature_diff ) then ! temperature diffusion

#ifdef WITH_OMP_GPU
         !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
         !$acc parallel loop
#endif
         do nR_out=1,n_r_max
            nR_out_p=nR_out+n_r_max
            nR_out_s=nR_out+2*n_r_max
            do nR=2,n_r_max-1
               nR_p=nR+n_r_max
               nR_s=nR+2*n_r_max

               ! W equation
               wpsMat(nR,nR_out)= rscheme_oc%rnorm *  (                        &
               &                 dLh*or2(nR)*rscheme_oc%rMat(nR,nR_out)        &
               &  - wimp_lin*hdif_vel*visc(nR)*dLh*or2(nR) * (                 &
               &                                rscheme_oc%d2rMat(nR,nR_out)   &
               &+(two*dLvisc(nR)-third*beta(nR))*rscheme_oc%drMat(nR,nR_out)   &
               &         -( dLh*or2(nR)+four*third*( dLvisc(nR)*beta(nR)       &
               &          +(three*dLvisc(nR)+beta(nR))*or1(nR)+dbeta(nR) )     &
               &          )                      *rscheme_oc%rMat(nR,nR_out) )  )

               ! Buoyancy
               wpsMat(nR,nR_out_s)=-rscheme_oc%rnorm*wimp_lin*             &
               &                    BuoFac*rgrav(nR)*rho0(nR)*             &
               &                                 rscheme_oc%rMat(nR,nR_out)

               ! Pressure gradient
               wpsMat(nR,nR_out_p)= rscheme_oc%rnorm*wimp_lin*(             &
               &                              rscheme_oc%drMat(nR,nR_out)   &
               &                    -beta(nR)* rscheme_oc%rMat(nR,nR_out) )

               ! P equation
               wpsMat(nR_p,nR_out)= rscheme_oc%rnorm * (                       &
               &             -dLh*or2(nR)*    rscheme_oc%drMat(nR,nR_out)      &
               &   -wimp_lin*hdif_vel*visc(nR)*dLh*or2(nR)      *(             &
               &                                 -rscheme_oc%d3rMat(nR,nR_out) &
               &         +( beta(nR)-dLvisc(nR) )*rscheme_oc%d2rMat(nR,nR_out) &
               &             +( dLh*or2(nR)+dbeta(nR)+dLvisc(nR)*beta(nR)      &
               &             +two*(dLvisc(nR)+beta(nR))*or1(nR) )*             &
               &                                   rscheme_oc%drMat(nR,nR_out) &
               &        -dLh*or2(nR)*( two*or1(nR)+dLvisc(nR)                  &
               &           +two*third*beta(nR)   )* rscheme_oc%rMat(nR,nR_out) ) )

               wpsMat(nR_p,nR_out_p)=-rscheme_oc%rnorm*wimp_lin*   &
               &                      dLh*or2(nR)*rscheme_oc%rMat(nR,nR_out)

               wpsMat(nR_p,nR_out_s)=0.0_cp

               ! S equation
               wpsMat(nR_s,nR_out_s)= rscheme_oc%rnorm * (                        &
               &                                    rscheme_oc%rMat(nR,nR_out) -  &
               &           wimp_lin*opr*hdif_s*kappa(nR)*(                        &
               &                                  rscheme_oc%d2rMat(nR,nR_out) +  &
               &      ( beta(nR)+two*dLtemp0(nR)+                                 &
               &        two*or1(nR)+dLkappa(nR) )* rscheme_oc%drMat(nR,nR_out) +  &
               &      ( ddLtemp0(nR)+dLtemp0(nR)*(                                &
               &  two*or1(nR)+dLkappa(nR)+dLtemp0(nR)+beta(nR) )   -              &
               &           dLh*or2(nR) )*           rscheme_oc%rMat(nR,nR_out) ) )

               wpsMat(nR_s,nR_out_p)= -wimp_lin*rscheme_oc%rnorm*      &
               &           hdif_s*kappa(nR)*opr*alpha0(nR)*orho1(nR)*             &
               &           ViscHeatFac*ThExpNb*(  rscheme_oc%d2rMat(nR,nR_out) +  &
               &      ( dLkappa(nR)+two*(dLalpha0(nR)+dLtemp0(nR)) -              &
               &        beta(nR) +two*or1(nR) ) *  rscheme_oc%drMat(nR,nR_out) +  &
               & ( (dLkappa(nR)+dLalpha0(nR)+dLtemp0(nR)+two*or1(nR)) *           &
               &        (dLalpha0(nR)+dLtemp0(nR)-beta(nR)) +                     &
               &        ddLalpha0(nR)+ddLtemp0(nR)-dbeta(nR)-                     &
               &        dLh*or2(nR) ) *             rscheme_oc%rMat(nR,nR_out) )


               !Advection of the background entropy u_r * dso/dr
               wpsMat(nR_s,nR_out)=rscheme_oc%rnorm*wimp_lin*dLh*      &
               &                   or2(nR)*dentropy0(nR)*orho1(nR)*               &
               &                                       rscheme_oc%rMat(nR,nR_out)

            end do
         end do
#ifdef WITH_OMP_GPU
         !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
         !$acc end parallel
#endif

      else ! entropy diffusion

#ifdef WITH_OMP_GPU
         !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
         !$acc parallel loop
#endif
         do nR_out=1,n_r_max
            nR_out_p=nR_out+n_r_max
            nR_out_s=nR_out+2*n_r_max
            do nR=2,n_r_max-1
               nR_p=nR+n_r_max
               nR_s=nR+2*n_r_max

               ! W equation
               wpsMat(nR,nR_out)= rscheme_oc%rnorm *  (                          &
               &                         dLh*or2(nR)*rscheme_oc%rMat(nR,nR_out)  &
               &   - wimp_lin*hdif_vel*visc(nR)*dLh*or2(nR) * (                  &
               &                                   rscheme_oc%d2rMat(nR,nR_out)  &
               &   +(two*dLvisc(nR)-third*beta(nR))*rscheme_oc%drMat(nR,nR_out)  &
               &         -( dLh*or2(nR)+four*third*( dLvisc(nR)*beta(nR)         &
               &          +(three*dLvisc(nR)+beta(nR))*or1(nR)+dbeta(nR) )       &
               &          )                         *rscheme_oc%rMat(nR,nR_out) ) )

               ! Buoyancy
               wpsMat(nR,nR_out_s)=-rscheme_oc%rnorm*wimp_lin*BuoFac*            &
               &                    rgrav(nR)*rho0(nR)*rscheme_oc%rMat(nR,nR_out)

               ! Pressure gradient
               wpsMat(nR,nR_out_p)= rscheme_oc%rnorm*wimp_lin*(             &
               &                                rscheme_oc%drMat(nR,nR_out) &
               &                      -beta(nR)* rscheme_oc%rMat(nR,nR_out) )

               ! P equation
               wpsMat(nR_p,nR_out)= rscheme_oc%rnorm * (                         &
               &                  -     dLh*or2(nR)*rscheme_oc%drMat(nR,nR_out)  &
               &  -wimp_lin*hdif_vel*visc(nR)*dLh*or2(nR)  *(                    &
                                                  -rscheme_oc%d3rMat(nR,nR_out)  &
               &   +( beta(nR)-dLvisc(nR) )*       rscheme_oc%d2rMat(nR,nR_out)  &
               &          +( dLh*or2(nR)+dbeta(nR)+dLvisc(nR)*beta(nR)           &
               &          +two*(dLvisc(nR)+beta(nR))*or1(nR) )*                  &
               &                                    rscheme_oc%drMat(nR,nR_out)  &
               &          -dLh*or2(nR)*( two*or1(nR)+dLvisc(nR)                  &
               &            +two*third*beta(nR)   )* rscheme_oc%rMat(nR,nR_out)  ) )

               wpsMat(nR_p,nR_out_p)= -rscheme_oc%rnorm*wimp_lin*dLh*            &
               &                       or2(nR)*rscheme_oc%rMat(nR,nR_out)

               wpsMat(nR_p,nR_out_s)=0.0_cp

               ! S equation
               wpsMat(nR_s,nR_out_s)= rscheme_oc%rnorm * (                       &
               &                                    rscheme_oc%rMat(nR,nR_out) - &
               &              wimp_lin*opr*hdif_s*kappa(nR)*(                    &
               &                                  rscheme_oc%d2rMat(nR,nR_out)+  &
               &      ( beta(nR)+dLtemp0(nR)+                                    &
               &        two*or1(nR)+dLkappa(nR) )*rscheme_oc%drMat(nR,nR_out) -  &
               &           dLh*or2(nR)*            rscheme_oc%rMat(nR,nR_out) ) )

               wpsMat(nR_s,nR_out_p)=0.0_cp ! temperature diffusion

               !Advection of the background entropy u_r * dso/dr
               wpsMat(nR_s,nR_out)=rscheme_oc%rnorm*wimp_lin*dLh*            &
               &                   or2(nR)*dentropy0(nR)*orho1(nR)*          &
               &                                   rscheme_oc%rMat(nR,nR_out)

            end do
         end do
#ifdef WITH_OMP_GPU
         !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
         !$acc end parallel
#endif
      end if

      !----- Factor for highest and lowest cheb:
#ifdef WITH_OMP_GPU
      !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc parallel loop
#endif
      do nR=1,n_r_max
         nR_p=nR+n_r_max
         nR_s=nR+2*n_r_max
         wpsMat(nR,1)            =rscheme_oc%boundary_fac*wpsMat(nR,1)
         wpsMat(nR,n_r_max)      =rscheme_oc%boundary_fac*wpsMat(nR,n_r_max)
         wpsMat(nR,n_r_max+1)    =rscheme_oc%boundary_fac*wpsMat(nR,n_r_max+1)
         wpsMat(nR,2*n_r_max)    =rscheme_oc%boundary_fac*wpsMat(nR,2*n_r_max)
         wpsMat(nR,2*n_r_max+1)  =rscheme_oc%boundary_fac*wpsMat(nR,2*n_r_max+1)
         wpsMat(nR,3*n_r_max)    =rscheme_oc%boundary_fac*wpsMat(nR,3*n_r_max)
         wpsMat(nR_p,1)          =rscheme_oc%boundary_fac*wpsMat(nR_p,1)
         wpsMat(nR_p,n_r_max)    =rscheme_oc%boundary_fac*wpsMat(nR_p,n_r_max)
         wpsMat(nR_p,n_r_max+1)  =rscheme_oc%boundary_fac*wpsMat(nR_p,n_r_max+1)
         wpsMat(nR_p,2*n_r_max)  =rscheme_oc%boundary_fac*wpsMat(nR_p,2*n_r_max)
         wpsMat(nR_p,2*n_r_max+1)=rscheme_oc%boundary_fac*wpsMat(nR_p,2*n_r_max+1)
         wpsMat(nR_p,3*n_r_max)  =rscheme_oc%boundary_fac*wpsMat(nR_p,3*n_r_max)
         wpsMat(nR_s,1)          =rscheme_oc%boundary_fac*wpsMat(nR_s,1)
         wpsMat(nR_s,n_r_max)    =rscheme_oc%boundary_fac*wpsMat(nR_s,n_r_max)
         wpsMat(nR_s,n_r_max+1)  =rscheme_oc%boundary_fac*wpsMat(nR_s,n_r_max+1)
         wpsMat(nR_s,2*n_r_max)  =rscheme_oc%boundary_fac*wpsMat(nR_s,2*n_r_max)
         wpsMat(nR_s,2*n_r_max+1)=rscheme_oc%boundary_fac*wpsMat(nR_s,2*n_r_max+1)
         wpsMat(nR_s,3*n_r_max)  =rscheme_oc%boundary_fac*wpsMat(nR_s,3*n_r_max)
      end do
#ifdef WITH_OMP_GPU
      !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc end parallel
#endif

      ! compute the linesum of each line
#ifdef WITH_OMP_GPU
      !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc parallel loop
#endif
      do nR=1,3*n_r_max
         wpsMat_fac(nR,1)=one/maxval(abs(wpsMat(nR,:)))
      end do
#ifdef WITH_OMP_GPU
      !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc end parallel
#endif

      ! now divide each line by the linesum to regularize the matrix
#ifdef WITH_OMP_GPU
      !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc parallel loop
#endif
      do nr=1,3*n_r_max
         wpsMat(nR,:) = wpsMat(nR,:)*wpsMat_fac(nR,1)
      end do
#ifdef WITH_OMP_GPU
      !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc end parallel
#endif

      ! also compute the rowsum of each column
#ifdef WITH_OMP_GPU
      !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc parallel loop
#endif
      do nR=1,3*n_r_max
         wpsMat_fac(nR,2)=one/maxval(abs(wpsMat(:,nR)))
      end do
#ifdef WITH_OMP_GPU
      !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc end parallel
#endif
      ! now divide each row by the rowsum
#ifdef WITH_OMP_GPU
      !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc parallel loop
#endif
      do nR=1,3*n_r_max
         wpsMat(:,nR) = wpsMat(:,nR)*wpsMat_fac(nR,2)
      end do
#ifdef WITH_OMP_GPU
      !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc end parallel
#endif

#ifdef USE_GPU
      call gpu_prepare_mat(wpsMat,3*n_r_max,3*n_r_max,wpsPivot,info,handle,devInfo)
#else
      call prepare_mat(wpsMat,3*n_r_max,3*n_r_max,wpsPivot,info)
#endif
      if ( info /= 0 ) then
         call abortRun('Singular matrix wpsMat!')
      end if

   end subroutine get_wpsMat
!-----------------------------------------------------------------------------
   subroutine get_ps0Mat(tscheme,psMat,psPivot,psMat_fac)

      !-- Input variable:
      class(type_tscheme), intent(in) :: tscheme

      !-- Output variables:
      real(cp), intent(out) :: psMat(2*n_r_max,2*n_r_max)
      integer,  intent(out) :: psPivot(2*n_r_max)
      real(cp), intent(out) :: psMat_fac(2*n_r_max,2)

      !-- Local variables:
      integer :: info,nCheb,nR_out,nR_out_p,nR,nR_p,n_cheb_in
      real(cp) :: work(n_r_max),work2(n_r_max)
      real(cp) :: wimp_lin

      wimp_lin = tscheme%wimp_lin(1)

      if ( l_temperature_diff ) then ! temperature diffusion

#ifdef WITH_OMP_GPU
         !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
         !$acc parallel loop
#endif
         do nR_out=1,n_r_max
            nR_out_p=nR_out+n_r_max
            do nR=1,n_r_max
               nR_p=nR+n_r_max

               psMat(nR,nR_out)= rscheme_oc%rnorm * (                              &
               &                                   rscheme_oc%rMat(nR,nR_out) -    &
               &          wimp_lin*opr*kappa(nR)*(                                 &
               &                                 rscheme_oc%d2rMat(nR,nR_out) +    &
               &      ( beta(nR)+two*dLtemp0(nR)+                                  &
               &       two*or1(nR)+dLkappa(nR) )* rscheme_oc%drMat(nR,nR_out) +    &
               &      ( ddLtemp0(nR)+dLtemp0(nR)*(                                 &
               &  two*or1(nR)+dLkappa(nR)+dLtemp0(nR)+beta(nR) ) ) *               &
               &                                   rscheme_oc%rMat(nR,nR_out) ) )

               psMat(nR,nR_out_p)= -wimp_lin*rscheme_oc%rnorm*kappa(nR)*           &
               &        opr*alpha0(nR)*orho1(nR)*ViscHeatFac*ThExpNb*(             &
               &                              rscheme_oc%d2rMat(nR,nR_out) +       &
               &      ( dLkappa(nR)+two*(dLalpha0(nR)+dLtemp0(nR)) -               &
               &    beta(nR) +two*or1(nR) ) *  rscheme_oc%drMat(nR,nR_out) +       &
               & ( (dLkappa(nR)+dLalpha0(nR)+dLtemp0(nR)+two*or1(nR)) *            &
               &        (dLalpha0(nR)+dLtemp0(nR)-beta(nR)) +                      &
               &        ddLalpha0(nR)+ddLtemp0(nR)-dbeta(nR) ) *                   &
               &                                rscheme_oc%rMat(nR,nR_out) )

               psMat(nR_p,nR_out)  = -rscheme_oc%rnorm*rho0(nR)*          &
               &                     BuoFac*rgrav(nR)*rscheme_oc%rMat(nR,nR_out)
               psMat(nR_p,nR_out_p)= rscheme_oc%rnorm *(                  &
               &                             rscheme_oc%drMat(nR,nR_out)- &
               &                     beta(nR)*rscheme_oc%rMat(nR,nR_out) )
            end do
         end do
#ifdef WITH_OMP_GPU
         !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
         !$acc end parallel
#endif

      else ! entropy diffusion

#ifdef WITH_OMP_GPU
         !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
         !$acc parallel loop
#endif
         do nR_out=1,n_r_max
           nR_out_p=nR_out+n_r_max
            do nR=1,n_r_max
               nR_p=nR+n_r_max

               psMat(nR,nR_out)    = rscheme_oc%rnorm * (                        &
               &                                    rscheme_oc%rMat(nR,nR_out) - &
               &         wimp_lin*opr*kappa(nR)*(                                &
               &                                  rscheme_oc%d2rMat(nR,nR_out) + &
               &    (beta(nR)+dLtemp0(nR)+two*or1(nR)+dLkappa(nR))*              &
               &                                   rscheme_oc%drMat(nR,nR_out) ) )
               psMat(nR,nR_out_p)  =0.0_cp ! entropy diffusion

               psMat(nR_p,nR_out)  = -rscheme_oc%rnorm*BuoFac*rho0(nR)* &
               &                     rgrav(nR)*rscheme_oc%rMat(nR,nR_out)
               psMat(nR_p,nR_out_p)= rscheme_oc%rnorm*(rscheme_oc%drMat(nR,nR_out)- &
               &                               beta(nR)*rscheme_oc%rMat(nR,nR_out) )
            end do
         end do
#ifdef WITH_OMP_GPU
         !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
         !$acc end parallel
#endif

      end if


      !----- Boundary condition:
#ifdef WITH_OMP_GPU
      !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc parallel loop
#endif
      do nR_out=1,rscheme_oc%n_max
         nR_out_p=nR_out+n_r_max

         if ( ktops == 1 ) then
            !--------- Constant entropy at CMB:
            psMat(1,nR_out)=rscheme_oc%rnorm*rscheme_oc%rMat(1,nR_out)
            psMat(1,nR_out_p)=0.0_cp
         else if ( ktops == 2) then
            !--------- Constant entropy flux at CMB:
            psMat(1,nR_out)=rscheme_oc%rnorm*rscheme_oc%drMat(1,nR_out)
            psMat(1,nR_out_p)=0.0_cp
         else if ( ktops == 3) then
            !--------- Constant temperature at CMB:
            psMat(1,nR_out)  =rscheme_oc%rnorm*temp0(1)*rscheme_oc%rMat(1,nR_out)
            psMat(1,nR_out_p)=rscheme_oc%rnorm*orho1(1)*alpha0(1)*temp0(1)* &
            &                ViscHeatFac*ThExpNb*rscheme_oc%rMat(1,nR_out)
         else if ( ktops == 4) then
            !--------- Constant temperature flux at CMB:
            psMat(1,nR_out)  =rscheme_oc%rnorm*temp0(1)*( rscheme_oc%drMat(1,nR_out)+ &
            &                           dLtemp0(1)*rscheme_oc%rMat(1,nR_out) )
            psMat(1,nR_out_p)=rscheme_oc%rnorm*orho1(1)*alpha0(1)*            &
            &                temp0(1)*ViscHeatFac*ThExpNb*(                   &
            &                     rscheme_oc%drMat(1,nR_out)+(dLalpha0(1)+    &
            &                dLtemp0(1)-beta(1))*rscheme_oc%rMat(1,nR_out) )
         end if

         if ( l_full_sphere ) then
            psMat(n_r_max,nR_out)=rscheme_oc%rnorm*rscheme_oc%drMat(n_r_max,nR_out)
            psMat(n_r_max,nR_out_p)=0.0_cp
         else
            if ( kbots == 1 ) then
               !--------- Constant entropy at ICB:
               psMat(n_r_max,nR_out)=rscheme_oc%rnorm*rscheme_oc%rMat(n_r_max,nR_out)
               psMat(n_r_max,nR_out_p)=0.0_cp
            else if ( kbots == 2) then
               !--------- Constant entropy flux at ICB:
               psMat(n_r_max,nR_out)=rscheme_oc%rnorm*rscheme_oc%drMat(n_r_max,nR_out)
               psMat(n_r_max,nR_out_p)=0.0_cp
            else if ( kbots == 3) then
               !--------- Constant temperature at ICB:
               psMat(n_r_max,nR_out)  =rscheme_oc%rnorm*          &
               &                       rscheme_oc%rMat(n_r_max,nR_out)*temp0(n_r_max)
               psMat(n_r_max,nR_out_p)=rscheme_oc%rnorm*                      &
               &                           rscheme_oc%rMat(n_r_max,nR_out)*   &
               &                      alpha0(n_r_max)*temp0(n_r_max)*         &
               &                      orho1(n_r_max)*ViscHeatFac*ThExpNb
            else if ( kbots == 4) then
               !--------- Constant temperature flux at ICB:
               psMat(n_r_max,nR_out)  =rscheme_oc%rnorm*temp0(n_r_max)*(           &
               &                                 rscheme_oc%drMat(n_r_max,nR_out)+ &
               &             dLtemp0(n_r_max)*rscheme_oc%rMat(n_r_max,nR_out) )
               psMat(n_r_max,nR_out_p)=rscheme_oc%rnorm*orho1(n_r_max)*        &
               &        alpha0(n_r_max)*temp0(n_r_max)*ViscHeatFac*ThExpNb*(   &
               &                          rscheme_oc%drMat(n_r_max,nR_out)+    &
               &              (dLalpha0(n_r_max)+dLtemp0(n_r_max)-             &
               &            beta(n_r_max))*rscheme_oc%rMat(n_r_max,nR_out) )
            end if
         end if

      end do
#ifdef WITH_OMP_GPU
      !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc end parallel
#endif

      ! In case density perturbations feed back on pressure (non-Boussinesq)
      ! Impose that the integral of (rho' r^2) vanishes
      if ( ViscHeatFac*ThExpNb /= 0.0_cp .and. ktopp == 1 ) then

         work(:)=ThExpNb*ViscHeatFac*ogrun(:)*alpha0(:)*r(:)*r(:)
         call rscheme_oc%costf1(work)
         work         =work*rscheme_oc%rnorm
         work(1)      =rscheme_oc%boundary_fac*work(1)
         work(n_r_max)=rscheme_oc%boundary_fac*work(n_r_max)

         work2(:)=-ThExpNb*alpha0(:)*temp0(:)*rho0(:)*r(:)*r(:)
         call rscheme_oc%costf1(work2)
         work2         =work2*rscheme_oc%rnorm
         work2(1)      =rscheme_oc%boundary_fac*work2(1)
         work2(n_r_max)=rscheme_oc%boundary_fac*work2(n_r_max)

         if ( rscheme_oc%version == 'cheb' ) then

#ifdef WITH_OMP_GPU
            !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
            !$acc parallel loop
#endif
            do nCheb=1,rscheme_oc%n_max
               nR_out_p=nCheb+n_r_max
               psMat(n_r_max+1,nR_out_p)=0.0_cp
               psMat(n_r_max+1,nCheb)   =0.0_cp
               do n_cheb_in=1,rscheme_oc%n_max
                  if (mod(nCheb+n_cheb_in-2,2)==0) then
                     psMat(n_r_max+1,nR_out_p)=psMat(n_r_max+1,nR_out_p)+           &
                     &                     (one/(one-real(n_cheb_in-nCheb,cp)**2)+  &
                     &                     one/(one-real(n_cheb_in+nCheb-2,cp)**2))*&
                     &                       work(n_cheb_in)*half*rscheme_oc%rnorm
                     psMat(n_r_max+1,nCheb)  =psMat(n_r_max+1,nCheb)+               &
                     &                     (one/(one-real(n_cheb_in-nCheb,cp)**2)+  &
                     &                     one/(one-real(n_cheb_in+nCheb-2,cp)**2))*&
                     &                     work2(n_cheb_in)*half*rscheme_oc%rnorm
                  end if
               end do
            end do
#ifdef WITH_OMP_GPU
            !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
            !$acc end parallel
#endif

         else

            !-- In the finite differences case, we restrict the integral boundary
            !-- condition to a trapezoidal rule of integration
#ifdef WITH_OMP_GPU
            !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
            !$acc parallel loop
#endif
            do nR_out=2,rscheme_oc%n_max-1
               nR_out_p=nR_out+n_r_max
               psMat(n_r_max+1,nR_out)  =half*work2(nR_out)*( r(nR_out+1)-r(nR_out-1) )
               psMat(n_r_max+1,nR_out_p)=half* work(nR_out)*( r(nR_out+1)-r(nR_out-1) )
            end do
#ifdef WITH_OMP_GPU
            !$omp end target teams distribute parallel do
            !$omp target update from(psMat)
#elif WITH_ACC_GPU
            !$acc end parallel
            !$acc update self(psMat)
#endif
            psMat(n_r_max+1,1)        =half*work2(1)*( r(2)-r(1) )
            psMat(n_r_max+1,n_r_max+1)=half* work(1)*( r(2)-r(1) )
            psMat(n_r_max+1,n_r_max)  =half*work2(n_r_max)*( r(n_r_max)-r(n_r_max-1) )
            psMat(n_r_max+1,2*n_r_max)=half* work(n_r_max)*( r(n_r_max)-r(n_r_max-1) )
#ifdef WITH_OMP_GPU
            !$omp target update to(psMat)
#elif WITH_ACC_GPU
            !$acc update device(psMat)
#endif

         end if

      else

#ifdef WITH_OMP_GPU
         !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
         !$acc parallel loop
#endif
         do nR_out=1,rscheme_oc%n_max
            nR_out_p=nR_out+n_r_max
            psMat(n_r_max+1,nR_out)  =0.0_cp
            psMat(n_r_max+1,nR_out_p)=rscheme_oc%rnorm*rscheme_oc%rMat(1,nR_out)
         end do
#ifdef WITH_OMP_GPU
         !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
         !$acc end parallel
#endif

      end if

      if ( rscheme_oc%n_max < n_r_max ) then ! fill with zeros !
#ifdef WITH_OMP_GPU
         !$omp target !teams distribute parallel do
#elif WITH_ACC_GPU
         !$acc kernels
#endif
         do nR_out=rscheme_oc%n_max+1,n_r_max
            nR_out_p=nR_out+n_r_max
            psMat(1,nR_out)          =0.0_cp
            psMat(n_r_max,nR_out)    =0.0_cp
            psMat(n_r_max+1,nR_out)  =0.0_cp
            psMat(2*n_r_max,nR_out)  =0.0_cp
            psMat(1,nR_out_p)        =0.0_cp
            psMat(n_r_max,nR_out_p)  =0.0_cp
            psMat(n_r_max+1,nR_out_p)=0.0_cp
         end do
#ifdef WITH_OMP_GPU
         !$omp end target !teams distribute parallel do
#elif WITH_ACC_GPU
         !$acc end kernels
#endif
      end if

      !----- Factors for highest and lowest cheb mode:
#ifdef WITH_OMP_GPU
      !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc parallel loop
#endif
      do nR=1,n_r_max
         nR_p=nR+n_r_max
         psMat(nR,1)          =rscheme_oc%boundary_fac*psMat(nR,1)
         psMat(nR,n_r_max)    =rscheme_oc%boundary_fac*psMat(nR,n_r_max)
         psMat(nR,n_r_max+1)  =rscheme_oc%boundary_fac*psMat(nR,n_r_max+1)
         psMat(nR,2*n_r_max)  =rscheme_oc%boundary_fac*psMat(nR,2*n_r_max)
         psMat(nR_p,1)        =rscheme_oc%boundary_fac*psMat(nR_p,1)
         psMat(nR_p,n_r_max)  =rscheme_oc%boundary_fac*psMat(nR_p,n_r_max)
         psMat(nR_p,n_r_max+1)=rscheme_oc%boundary_fac*psMat(nR_p,n_r_max+1)
         psMat(nR_p,2*n_r_max)=rscheme_oc%boundary_fac*psMat(nR_p,2*n_r_max)
      end do
#ifdef WITH_OMP_GPU
      !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc end parallel
#endif

      ! compute the linesum of each line
#ifdef WITH_OMP_GPU
      !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc parallel loop
#endif
      do nR=1,2*n_r_max
         psMat_fac(nR,1)=one/maxval(abs(psMat(nR,:)))
      end do
#ifdef WITH_OMP_GPU
      !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc end parallel
#endif
      ! now divide each line by the linesum to regularize the matrix
#ifdef WITH_OMP_GPU
      !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc parallel loop
#endif
      do nr=1,2*n_r_max
         psMat(nR,:) = psMat(nR,:)*psMat_fac(nR,1)
      end do
#ifdef WITH_OMP_GPU
      !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc end parallel
#endif

      ! also compute the rowsum of each column
#ifdef WITH_OMP_GPU
      !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc parallel loop
#endif
      do nR=1,2*n_r_max
         psMat_fac(nR,2)=one/maxval(abs(psMat(:,nR)))
      end do
#ifdef WITH_OMP_GPU
      !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc end parallel
#endif
      ! now divide each row by the rowsum
#ifdef WITH_OMP_GPU
      !$omp target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc parallel loop
#endif
      do nR=1,2*n_r_max
         psMat(:,nR) = psMat(:,nR)*psMat_fac(nR,2)
      end do
#ifdef WITH_OMP_GPU
      !$omp end target teams distribute parallel do
#elif WITH_ACC_GPU
      !$acc end parallel
#endif

      !---- LU decomposition:
#ifdef USE_GPU
      call gpu_prepare_mat(psMat,2*n_r_max,2*n_r_max,psPivot,info,handle,devInfo)
#else
      call prepare_mat(psMat,2*n_r_max,2*n_r_max,psPivot,info)
#endif
      if ( info /= 0 ) then
         call abortRun('! Singular matrix ps0Mat!')
      end if

   end subroutine get_ps0Mat
!-----------------------------------------------------------------------------
end module updateWPS_mod
