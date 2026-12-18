! tara's driver for Hurley's SSE (ADR 005): reads one request a line, writes one line of results, full precision.
!   Z z                          zpars(1..14)
!   S z kw mass mt               tm, tn, tscls(1..14), lums(1..8), GB(1..9) of `star`
!   E z kw mass age neta hewind  kw, mt, mc, lum, r, steps, tphys of `evolv1` from a fresh star to `age` Myr
!   P x                          x**n for each integer power the SSE Fortran uses, as gfortran lowers it
! The other settings are Hurley's evolve.in's, as 1.1.0's defaults are.
program driver
    implicit none
    integer, parameter :: dp = kind(1.d0)
    integer :: idum, ceflag, tflag, ifflag, nsflag, wdflag, bhflag, kw, ios, i
    real(dp) :: neta, bwind, hewind, mxns, sigma, pts1, pts2, pts3
    real :: scm(50000, 14), spp(20, 3)
    common /value3/ idum
    common /flags/ ceflag, tflag, ifflag, nsflag, wdflag
    common /value1/ neta, bwind, hewind, mxns
    common /value4/ sigma, bhflag
    common /points/ pts1, pts2, pts3
    common /single/ scm, spp
    real(dp) :: z, zlast, mass, mt, age, zpars(20), tm, tn, tscls(20), lums(10), gb(10)
    real(dp) :: r, lum, mc, rc, menv, renv, ospin, epoch, tphys, tphysf, dtp, x
    character(len=200) :: line

    ceflag = 0; tflag = 1; ifflag = 0; nsflag = 1; wdflag = 1; bhflag = 0
    bwind = 0.d0; mxns = 3.d0; sigma = 190.d0
    pts1 = 0.05d0; pts2 = 0.01d0; pts3 = 0.02d0
    idum = -999
    zlast = -1.d0
    do
        read (*, '(a)', iostat=ios) line
        if (ios /= 0) exit
        if (line(1:1) == 'P') then
            read (line(2:), *) x
            write (*, '(16(1x,es24.16e3))') x**2, x**3, x**4, x**5, x**6, x**7, x**8, x**9, x**10, x**11, x**19, x**40
            cycle
        end if
        read (line(2:), *) z
        if (z /= zlast) call zcnsts(z, zpars)
        zlast = z
        if (line(1:1) == 'Z') then
            write (*, '(14(1x,es24.16e3))') zpars(1:14)
        else if (line(1:1) == 'S') then
            read (line(2:), *) z, kw, mass, mt
            tm = 0.d0; tn = 0.d0; tscls = 0.d0; lums = 0.d0; gb = 0.d0
            call star(kw, mass, mt, tm, tn, tscls, lums, gb, zpars)
            write (*, '(33(1x,es24.16e3))') tm, tn, tscls(1:14), lums(1:8), gb(1:9)
        else
            read (line(2:), *) z, kw, mass, age, neta, hewind
            mt = mass; tphys = 0.d0; epoch = 0.d0; ospin = 0.d0; dtp = 0.d0
            tphysf = age
            call evolv1(kw, mass, mt, r, lum, mc, rc, menv, renv, ospin, epoch, tm, tphys, tphysf, dtp, z, zpars)
            i = 1
            do while (scm(i, 1) >= 0.0)
                i = i + 1
            end do
            write (*, '(i3,4(1x,es24.16e3),i7,1x,es24.16e3)') kw, mt, mc, lum, r, i - 1, tphys
        end if
        flush (6)
    end do
end program driver
