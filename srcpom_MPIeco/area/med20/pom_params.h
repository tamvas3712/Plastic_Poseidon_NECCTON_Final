!     pom_params.h
!          INCLUDED IN: comblk.h,
!                       mappings.f90
!                        make_eco_gradsAVall.f
!**********************************************************************

    integer ::   im, jm, kb, imm1, jmm1, kbm1
    integer ::   imm2, jmm2, kbm2
    integer ::   lij, lij2, lijk, lijkm2
    integer ::   lijm1, lijkm1
    integer ::   lik, ljk

    parameter (im=872,jm=317,kb=25,imm1=im-1,jmm1=jm-1,kbm1=kb-1)
    parameter (imm2=im-2,jmm2=jm-2,kbm2=kb-2)
    parameter (lij=im*jm,lij2=lij*2,lijk=lij*kb,lijkm2=lij*kbm2)
    parameter (lijm1=im*(jm-1),lijkm1=lij*kbm1)
    parameter (lik=im*kb,ljk=jm*kb)

    integer ::   ime, jme, kbe
    integer ::   imm1e, jmm1e, kbm1e
    integer ::   imm2e, jmm2e, kbm2e

    parameter (ime=im, jme=jm, kbe=kb)
    parameter (imm1e=ime-1, jmm1e=jme-1, kbm1e=kbe-1)
    parameter (imm2e=ime-2, jmm2e=jme-2, kbm2e=kbe-2)

    integer :: lije, lij2e, lijke, lijkm2e, lijm1e, lijkm1e

    parameter (lije=imm2e*jmm2e,lij2e=lije*2,lijke=lije*kbm1e)
    parameter (   lijkm2e=lije*kbm2e)
    parameter (lijm1e=ime*(jme-1),lijkm1e=lije*kbm1e)


