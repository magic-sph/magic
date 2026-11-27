module algebra_hipfort

#ifdef USE_GPU

   use precision_mod, only: cp
   use constants, only: one
   use iso_c_binding
   use hipfort_check
   use hipfort_hipblas
   use omp_lib
   use hipfort_check, only: hipCheck
   use hipfort, only: hipDeviceSynchronize
#ifdef WITH_ACC_GPU
   use openacc
   use cublas
#endif

   implicit none

   private

   real(cp), parameter :: zero_tolerance=1.0e-15_cp

   public :: gpu_blas_handle, gpu_prepare_mat, gpu_solve_mat

   type :: gpu_blas_handle
#ifdef WITH_OMP_GPU
      type(c_ptr) :: handle = c_null_ptr
#elif defined(WITH_ACC_GPU)
      type(cublasHandle) :: handle
      integer(c_int) :: info
#endif
   end type gpu_blas_handle

   interface gpu_solve_mat
      module procedure gpu_solve_mat_real_rhs
      module procedure gpu_solve_mat_complex_rhs
      module procedure gpu_solve_mat_real_rhs_multi
   end interface gpu_solve_mat

contains

   subroutine gpu_solve_mat_complex_rhs(a,len_a,n,pivot,tmpr,tmpi,handle,devInfo)

      !
      !  This routine does the backward substitution into a LU-decomposed real
      !  matrix a (to solve a * x = bc1) were bc1 is the right hand side
      !  vector. On return x is stored in bc1.
      !

      !-- Input variables:
      integer,        intent(in) :: n          ! dimension of problem
      integer,        intent(in) :: len_a      ! first dim of a
      integer,        intent(in) :: pivot(n)   ! pivot pointer of legth n
      real(cp),       intent(in) :: a(len_a,n) ! real n X n matrix

      !-- Output variables
      real(cp),    intent(inout) :: tmpr(n) ! on input RHS of problem
      real(cp),    intent(inout) :: tmpi(n) ! on input RHS of problem
      type(gpu_blas_handle), intent(inout) :: handle
      integer,     intent(inout) :: devInfo(:)

#ifdef WITH_ACC_GPU
      integer, parameter :: batchSize=1
      type(c_devptr) :: devptrA(batchSize), devptrRhsr(batchSize), devptrRhsi(batchSize)
      integer :: k

      !$acc host_data use_device(a, tmpr, tmpi)
      do k = 1, batchSize
         devptrA(k)=c_devloc(a(1,1))
         devptrRhsr(k)=c_devloc(tmpr(1))
         devptrRhsi(k)=c_devloc(tmpi(1))
      end do
      !$acc end host_data
      !$acc enter data copyin(devptrA,devptrRhsr,devptrRhsi)

      handle%info = cublasSetStream(handle%handle, acc_get_cuda_stream(acc_async_sync))
#endif

#if (DEFAULT_PRECISION==sngl)
#ifdef WITH_OMP_GPU
      !$omp target data use_device_addr(a, pivot, tmpr, tmpi, devInfo)
      call hipblasCheck(hipblasSgetrs(handle%handle, HIPBLAS_OP_N, n, 1, c_loc(a), len_a, c_loc(pivot), &
      &                               c_loc(tmpr), n, c_loc(devInfo)))
      call hipblasCheck(hipblasSgetrs(handle%handle, HIPBLAS_OP_N, n, 1, c_loc(a), len_a, c_loc(pivot), &
      &                               c_loc(tmpi), n, c_loc(devInfo)))
      !$omp end target data
#elif WITH_ACC_GPU
      !$acc host_data use_device(devptrA, pivot, devptrRhsr,devptrRhsi)
      handle%info  = cublasSgetrsBatched(handle%handle, CUBLAS_OP_N, n, 1, devptrA, len_a, pivot, devptrRhsr, n, devInfo(1), batchSize)
      handle%info  = cublasSgetrsBatched(handle%handle, CUBLAS_OP_N, n, 1, devptrA, len_a, pivot, devptrRhsi, n, devInfo(1), batchSize)
      !$acc end host_data
      !$acc exit data delete(devptrA, devptrRhsr, devptrRhsi)
      !$acc update host(devInfo)
#endif
#elif (DEFAULT_PRECISION==dble)
      !-- NOTE: We can replace these two calls by a single to hipblasZgetrs direcly on input complex rhs
#ifdef WITH_OMP_GPU
      !$omp target data use_device_addr(a, pivot, tmpr, tmpi, devInfo)
      call hipblasCheck(hipblasDgetrsBatched(handle%handle, HIPBLAS_OP_N, n, 1, c_loc(a), len_a, c_loc(pivot), &
      &                               c_loc(tmpr), n, c_loc(devInfo),1))
      call hipblasCheck(hipblasDgetrsBatched(handle%handle, HIPBLAS_OP_N, n, 1, c_loc(a), len_a, c_loc(pivot), &
      &                               c_loc(tmpi), n, c_loc(devInfo),1)) 
      !$omp end target data
#elif WITH_ACC_GPU
      !$acc host_data use_device(devptrA, pivot, devptrRhsr,devptrRhsi)
      handle%info  = cublasDgetrsBatched(handle%handle, CUBLAS_OP_N, n, 1, devptrA, len_a, pivot, devptrRhsr, n, devInfo(1), batchSize)
      handle%info  = cublasDgetrsBatched(handle%handle, CUBLAS_OP_N, n, 1, devptrA, len_a, pivot, devptrRhsi, n, devInfo(1), batchSize)
      !$acc end host_data
      !$acc exit data delete(devptrA, devptrRhsr, devptrRhsi)
      !$acc update host(devInfo)
#endif
#endif

#ifdef WITH_OMP_GPU
      call hipCheck(hipDeviceSynchronize())
#endif

   end subroutine gpu_solve_mat_complex_rhs
!-----------------------------------------------------------------------------
   subroutine gpu_solve_mat_real_rhs_multi(a,len_a,n,pivot,rhs,nRHSs,idx,handle,devInfo)
      !
      !  This routine does the backward substitution into a LU-decomposed real
      !  matrix a (to solve a * x = bc ) simultaneously for nRHSs real
      !  vectors bc. On return the results are stored in the bc.
      !

      !-- Input variables:
      integer,  intent(in)       :: n           ! dimension of problem
      integer,  intent(in)       :: len_a       ! leading dimension of a
      integer,  intent(in)       :: pivot(n)    ! pivot pointer of length n
      real(cp), intent(in)       :: a(len_a,n)  ! real n X n matrix
      integer,  intent(in)       :: nRHSs       ! number of right-hand sides
      
      integer,optional,intent(in)    :: idx     ! l to set GPU stream in consistency with ACC stream in updates
      real(cp), intent(inout)    :: rhs(:,:)    ! on input RHS of problem
      type(gpu_blas_handle), intent(inout) :: handle
      integer,  intent(inout)    :: devInfo(:)

#ifdef WITH_ACC_GPU
      integer, parameter :: batchSize=1
      type(c_devptr) :: devptrA(batchSize), devptrRhs(batchSize)
      integer :: k, stream

      ! Distribute calls to cuBlas among 16 GPU streams
      stream = mod(idx,16)

      !$acc host_data use_device(a, rhs)
      do k = 1, batchSize
         devptrA(k)=c_devloc(a(1,1))
         devptrRhs(k)=c_devloc(rhs(1,1))
      end do
      !$acc end host_data
      !$acc enter data copyin(devptrA, devptrRhs) async(stream)

      handle%info = cublasSetStream(handle%handle, acc_get_cuda_stream(stream))
#endif

#if (DEFAULT_PRECISION==sngl)
#ifdef WITH_OMP_GPU
      !$omp target data use_device_addr(a, pivot, rhs, devInfo)
      call hipblasCheck(hipblasSgetrs(handle%handle, HIPBLAS_OP_N, n, nRHSs, c_loc(a(1:n,1:n)), n, c_loc(pivot(1:n)), &
      &                               c_loc(rhs(1:n,:)), n, c_loc(devInfo)))
      !$omp end target data
#elif WITH_ACC_GPU
      !$acc host_data use_device(devptrA, pivot, devptrRhs)
      handle%info  = cublasSgetrsBatched(handle%handle, CUBLAS_OP_N, n, nRHSs, devptrA, len_a, pivot, devptrRhs, n, devInfo(1), batchSize)
      !$acc end host_data
      !$acc exit data delete(devptrA, devptrRhs) async(stream)
      !$acc update host(devInfo) async(stream)
#endif
#elif (DEFAULT_PRECISION==dble)
#ifdef WITH_OMP_GPU
      !$omp target data use_device_addr(a, pivot, rhs, devInfo)
      call hipblasCheck(hipblasDgetrs(handle%handle, HIPBLAS_OP_N, n, nRHSs, c_loc(a(1:n,1:n)), n, c_loc(pivot(1:n)), &
      &                               c_loc(rhs(1:n,:)), n, c_loc(devInfo)))
      !$omp end target data
#elif WITH_ACC_GPU
      !$acc host_data use_device(devptrA, pivot, devptrRhs)
      handle%info  = cublasDgetrsBatched(handle%handle, CUBLAS_OP_N, n, nRHSs, devptrA, len_a, pivot, devptrRhs, n, devInfo(1), batchSize)
      !$acc end host_data
      !$acc exit data delete(devptrA, devptrRhs) async(stream)
      !$acc update host(devInfo) async(stream)
#endif
#endif

#ifdef WITH_OMP_GPU
      call hipCheck(hipDeviceSynchronize())
#elif WITH_ACC_GPU
#endif

   end subroutine gpu_solve_mat_real_rhs_multi
!-----------------------------------------------------------------------------
   subroutine gpu_solve_mat_real_rhs(a,len_a,n,pivot,rhs,handle,devInfo)
      !
      !  Backward substitution of vector b into lu-decomposed matrix a
      !  to solve  a * x = b for a single real vector b
      !

      !-- Input variables:
      integer,  intent(in)       :: n         ! dim of problem
      integer,  intent(in)       :: len_a     ! first dim of a
      integer,  intent(in)       :: pivot(n)  ! pivot information
      real(cp), intent(in)       :: a(len_a,n)

      !-- Output: solution stored in rhs(n)
      real(cp), intent(inout)    :: rhs(n)
      type(gpu_blas_handle), intent(inout) :: handle
      integer, intent(inout)     :: devInfo(:)

#ifdef WITH_ACC_GPU
      integer, parameter :: batchSize=1
      type(c_devptr) :: devptrA(batchSize), devptrRhs(batchSize)
      integer :: k

      !$acc host_data use_device(a, rhs)
      do k = 1, batchSize
         devptrA(k)=c_devloc(a(1,1))
         devptrRhs(k)=c_devloc(rhs(1))
      end do
      !$acc end host_data
      !$acc enter data copyin(devptrA, devptrRhs)

      handle%info = cublasSetStream(handle%handle, acc_get_cuda_stream(acc_async_sync))

#endif
#if (DEFAULT_PRECISION==sngl)
#ifdef WITH_OMP_GPU
      !$omp target data use_device_addr(a, pivot, rhs, devInfo)
      call hipblasCheck(hipblasSgetrs(handle, HIPBLAS_OP_N, n, 1, c_loc(a), len_a, c_loc(pivot), &  !!! OA to implement
      &                               c_loc(rhs), n, c_loc(devInfo)))
      !$omp end target data
#elif WITH_ACC_GPU
      !$acc host_data use_device(devptrA, pivot, devptrRhs)
      handle%info  = cublasSgetrsBatched(handle%handle, CUBLAS_OP_N, n, 1, devptrA, len_a, pivot, devptrRhs, n, devInfo(1), batchSize)
      !$acc end host_data
      !$acc exit data delete(devptrA, devptrRhs)
      !$acc update host(devInfo)
#endif
#elif (DEFAULT_PRECISION==dble)
#ifdef WITH_OMP_GPU
      !$omp target data use_device_addr(a, pivot, rhs, devInfo)
      call hipblasCheck(hipblasDgetrs(handle%handle, HIPBLAS_OP_N, n, 1, c_loc(a), len_a, c_loc(pivot), &
      &                               c_loc(rhs), n, c_loc(devInfo)))
      !$omp end target data
#elif WITH_ACC_GPU
      !$acc host_data use_device(devptrA, pivot, devptrRhs)
      handle%info  = cublasDgetrsBatched(handle%handle, CUBLAS_OP_N, n, 1, devptrA, len_a, pivot, devptrRhs, n, devInfo(1), batchSize)
      !$acc end host_data
      !$acc exit data delete(devptrA, devptrRhs)
      !$acc update host(devInfo)
#endif
#endif

#ifdef WITH_OMP_GPU
      call hipCheck(hipDeviceSynchronize())
#elif WITH_ACC_GPU
#endif

   end subroutine gpu_solve_mat_real_rhs
!-----------------------------------------------------------------------------
   subroutine gpu_prepare_mat(a,len_a,n,pivot,info,handle,devInfo)
      !
      ! LU decomposition of the real matrix a(n,n) via gaussian elimination
      !

      !-- Input variables:
      integer,  intent(in)       :: len_a,n
      real(cp), intent(inout)    :: a(len_a,n)
      integer,  intent(inout)    :: devInfo(:)
      type(gpu_blas_handle), intent(inout) :: handle
      
      !-- Output variables:
      integer, intent(out) :: pivot(:)   ! pivoting information
      integer, intent(out) :: info

#ifdef WITH_ACC_GPU
      integer, parameter :: batchSize=1
      type(c_devptr) :: devptrA(batchSize)
      integer :: k

      !$acc host_data use_device(a)
      do k = 1, batchSize
         devptrA(k)=c_devloc(a(1,1))
      end do
      !$acc end host_data
      !$acc enter data copyin(devptrA) 

      handle%info = cublasSetStream(handle%handle, acc_get_cuda_stream(acc_async_sync))
#endif

#ifdef WITH_LIBFLAME
      !$omp critical
#endif

#if (DEFAULT_PRECISION==sngl)
#ifdef WITH_OMP_GPU
      !$omp target data use_device_addr(a, pivot, devInfo)
      call hipblasCheck(hipblasSgetrf(handle%handle, n, c_loc(a), n, c_loc(pivot(1:n)), c_loc(devInfo)))
      !$omp end target data
      !$omp target update from(devInfo)
#elif WITH_ACC_GPU
      !$acc host_data use_device(devptrA, pivot, devInfo)
      handle%info = cublasSgetrfBatched(handle%handle, n, devptrA, n, pivot, devInfo, batchSize)
      !$acc end host_data
      !$acc update host(devInfo)
#endif
#elif (DEFAULT_PRECISION==dble)
#ifdef WITH_OMP_GPU
      !$omp target data use_device_addr(a, pivot, devInfo)
      call hipblasCheck(hipblasDgetrf(handle%handle, n, c_loc(a(1:n,1:n)), n, c_loc(pivot(1:n)), c_loc(devInfo)))
      !$omp end target data
      !$omp target update from(devInfo)
#elif WITH_ACC_GPU
      !$acc host_data use_device(devptrA, pivot, devInfo)
      handle%info = cublasDgetrfBatched(handle%handle, n, devptrA, n, pivot, devInfo, batchSize)
      !$acc end host_data
      !$acc update host(devInfo)
      !$acc exit data delete(devptrA)
#endif
#endif
      info = devInfo(1)

#ifdef WITH_LIBFLAME
      !$omp end critical
#endif

#ifdef WITH_OMP_GPU
      call hipCheck(hipDeviceSynchronize())
#elif WITH_ACC_GPU
#endif

   end subroutine gpu_prepare_mat
!-----------------------------------------------------------------------------

#endif

end module algebra_hipfort
