! Copyright (c) 2008-2020, UCHICAGO ARGONNE, LLC.
! Copyright (c) 2025-2026, The Neko Authors
!
! The UChicago Argonne, LLC as Operator of Argonne National
! Laboratory holds copyright in the Software. The copyright holder
! reserves all rights except those expressly granted to licensees,
! and U.S. Government license rights.
!
! Redistribution and use in source and binary forms, with or without
! modification, are permitted provided that the following conditions
! are met:
!
! 1. Redistributions of source code must retain the above copyright
! notice, this list of conditions and the disclaimer below.
!
! 2. Redistributions in binary form must reproduce the above copyright
! notice, this list of conditions and the disclaimer (as noted below)
! in the documentation and/or other materials provided with the
! distribution.
!
! 3. Neither the name of ANL nor the names of its contributors
! may be used to endorse or promote products derived from this software
! without specific prior written permission.
!
! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
! "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
! LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
! FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL
! UCHICAGO ARGONNE, LLC, THE U.S. DEPARTMENT OF
! ENERGY OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
! SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED
! TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
! DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
! THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
! (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
! OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
!
! Additional BSD Notice
! ---------------------
! 1. This notice is required to be provided under our contract with
! the U.S. Department of Energy (DOE). This work was produced at
! Argonne National Laboratory under Contract
! No. DE-AC02-06CH11357 with the DOE.
!
! 2. Neither the United States Government nor UCHICAGO ARGONNE,
! LLC nor any of their employees, makes any warranty,
! express or implied, or assumes any liability or responsibility for the
! accuracy, completeness, or usefulness of any information, apparatus,
! product, or process disclosed, or represents that its use would not
! infringe privately-owned rights.
!
! 3. Also, reference herein to any specific commercial products, process,
! or services by trade name, trademark, manufacturer or otherwise does
! not necessarily constitute or imply its endorsement, recommendation,
! or favoring by the United States Government or UCHICAGO ARGONNE LLC.
! The views and opinions of authors expressed
! herein do not necessarily state or reflect those of the United States
! Government or UCHICAGO ARGONNE, LLC, and shall
! not be used for advertising or product endorsement purposes.
!
module dfsem
  use num_types, only : rp
  use field, only : field_t
  use coefs, only : coef_t
  use dofmap, only : dofmap_t
  use json_module, only : json_file
  use json_utils, only : json_get, json_get_or_default
  use neko_config, only : NEKO_BCKND_DEVICE
  use comm, only : NEKO_COMM, MPI_REAL_PRECISION, pe_rank
  use mpi_f08, only : MPI_Bcast, MPI_Allreduce, MPI_IN_PLACE, MPI_SUM
  use logger, only : LOG_SIZE, neko_log
  use utils, only : neko_error
  use, intrinsic :: iso_c_binding, only : c_ptr, C_NULL_PTR
  implicit none
  private

  !> Divergence-free synthetic eddy inflow generator.
  type, public :: dfsem_t

     ! read parameters from the case file

     ! build inlet geometry once at initialisation

     ! eddy cloud, replicated on every rank
     

   contains

     !> Read parameters and profiles, build the inlet geometry, seed the cloud.
     !> Advance the eddy cloud by one time step. Call once per step.
     !> Evaluate the inlet velocity. use field_dirichlet_update.

  end type dfsem_t

contains

  !> Initialise the generator.
  subroutine dfsem_init()
    ! Runtime parameters.
    ! Eddy cloud.
  end subroutine dfsem_init

  !> Read the inflow profile table.
  !! the anisotropic scheme
  subroutine dfsem_read_profile()
  end subroutine dfsem_read_profile

  !> Build the inlet geometry.
  subroutine dfsem_setup_geometry()
  end subroutine dfsem_setup_geometry

  !> Local to global axes rotation of Reynolds stress tensor.
  subroutine dfsem_principal_axes()
  end subroutine dfsem_principal_axes

  !> Seed the eddy cloud.
  subroutine dfsem_seed()
  end subroutine dfsem_seed

  !> Generate one eddy.
  subroutine dfsem_new_eddy()
  end subroutine dfsem_new_eddy

  !> Eddy intensity variance in the principal frame, Eq. 13.
  subroutine dfsem_intensity()
  end subroutine dfsem_intensity

  !> Advance the eddy cloud by one time step.
  subroutine dfsem_advect()
  end subroutine dfsem_advect

  !> Evaluate the inlet velocity field.
  subroutine dfsem_method()
  end subroutine dfsem_method

end module dfsem