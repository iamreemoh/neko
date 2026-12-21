module inflow_profile
  use neko
  implicit none
  private
  integer :: np = 0
  real(kind=rp), allocatable :: tab(:,:)     ! (np, 8): d U uu vv ww uv k eps
  public :: profile_read, wall_distance, profile_eval
contains

  !> Read the table (lines starting with # are skipped). Every rank reads it; it's tiny.
  subroutine profile_read(fname)
    character(len=*), intent(in) :: fname
    character(len=512) :: line
    integer :: unit, ios, i, pass
    do pass = 1, 2                    ! pass 1: count rows, pass 2: read them
       open(newunit=unit, file=fname, status='old', action='read')
       i = 0
       do
          read(unit, '(A)', iostat=ios) line
          if (ios /= 0) exit
          if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
          i = i + 1
          if (pass == 2) read(line, *) tab(i, :)
       end do
       close(unit)
       if (pass == 1) then
          np = i
          allocate(tab(np, 8))
       end if
    end do
  end subroutine profile_read

  !> Distance to the nearest wall; walls at y = -1 and y = +1.
  pure function wall_distance(y) result(d)
    real(kind=rp), intent(in) :: y
    real(kind=rp) :: d
    d = 1.0_rp - abs(y)
  end function wall_distance

  !> Linear interpolation in d, CLAMPED: outside the table, use the end value.
  !> Returns (U, uu, vv, ww, uv, k, eps).
  function profile_eval(d) result(v)
    real(kind=rp), intent(in) :: d
    real(kind=rp) :: v(7), w
    integer :: lo, hi, mid
    if (d <= tab(1, 1)) then
       v = tab(1, 2:8);  return
    else if (d >= tab(np, 1)) then
       v = tab(np, 2:8); return       ! <- the clamp past the last entry
    end if
    lo = 1; hi = np                   ! binary search for tab(lo,1) <= d < tab(hi,1)
    do while (hi - lo > 1)
       mid = (lo + hi) / 2
       if (tab(mid, 1) <= d) then
          lo = mid
       else
          hi = mid
       end if
    end do
    w = (d - tab(lo, 1)) / (tab(hi, 1) - tab(lo, 1))
    v = (1.0_rp - w) * tab(lo, 2:8) + w * tab(hi, 2:8)
  end function profile_eval
end module inflow_profile