! (C) Copyright 1989- ECMWF.
! 
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction.
!

SUBROUTINE PRESET_WGRIB_TEMPLATE(CT, IGRIB_HANDLE, NGRIBV, LLCREATE, NBITSPERVALUE)

!----------------------------------------------------------------------

!**** *PRESET_WGRIB_TEMPLATE* SETS DEFAULT VALUES FOR GRIB TEMPLATES

!     J. BIDLOT    ECMWF JUNE 2009

!*    PURPOSE.
!     --------

!     GET A GRIB TEMPLATE FROM FILE OR FROM THE IFS
!     AND MODIFY IT ACCORDINGLY.

!**   INTERFACE.
!     ----------

!     SUBROUTINE PRESET_WGRIB_TEMPLATE(CT, IGRIB_HANDLE, LLCREATE, NBITSPERVALUE)
!                INPUT:
!                CT           : "I" for INTEGRATED PARAMETERS AND
!                               "S" for SPECTRA
!                OUTPUT:
!                IGRIB_HANDLE : GRIB HANDLE THAT WILL BE CREATED. 

!                OPTIONAL INPUT:
!                NGRIBV         GRIB VERSION TO BE USED (if absent then = NGRIB_VERSION)
!                LLCREATE       IF TRUE, FORCE CREATION OF TEMPLATE FROM FILE
!                NBITSPERVALUE  NUMBER OF BITS FOR CODING. 
!                               IF PRESENT, IT WILL OVERRULE NGRBRESI AND NGRBRESS

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!       NONE.

!-------------------------------------------------------------------

      USE PARKIND_WAVE, ONLY : JWIM, JWRB, JWRU

      USE YOWCOUP  , ONLY : LWCOUSAMEGRID
      USE YOWFRED  , ONLY : FR       ,TH
      USE YOWGRIBHD, ONLY : NGRIB_VERSION,  LL_GRID_SIMPLE_MATRIX,      &
     &            NTENCODE ,IMDLGRBID_G,IMDLGRBID_M      ,NGRBRESI ,    &
     &            NGRBRESS, LGRHDIFS ,LNEWLVTP, NSPEC2TMPD, NSPEC2TMPP, &
     &            NGRIB_TABLES_VERSION
      USE YOWGRIB_HANDLES , ONLY : NGRIB_HANDLE_IFS, NGRIB_HANDLE_IFS2
      USE YOWMAP   , ONLY : IRGG     ,IQGAUSS  ,DAMOWEP   ,DAMOSOP   ,  &
     &            DAMOEAP  ,DAMONOP  ,DXDELLA  ,DXDELLO   ,NLONRGG   ,  &
     &            NGX      ,NGY      ,CLDOMAIN
      USE YOWPARAM , ONLY : NANG     ,NFRE_RED
      USE YOWPCONS , ONLY : ZMISS    ,DEG
      USE YOWSTAT  , ONLY : NENSFNB  ,NTOTENS  ,NSYSNB   ,NMETNB   ,    &
     &            MARSTYPE ,YCLASS   ,YEXPVER  ,ISTREAM  ,NLOCGRB  ,    &
     &            NCONSENSUS,NDWD    ,NMFR     ,NNCEP    ,NUKM     ,    &
     &            IREFDATE
      USE YOWTEST  , ONLY : IU06

      USE YOWGRIB  , ONLY : IGRIB_NEW_FROM_SAMPLES, &
                          & IGRIB_CLONE, &
                          & IGRIB_SET_VALUE, &
                          & IGRIB_GET_VALUE, &
                          & IGRIB_IS_DEFINED
      USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK, JPHOOK
      USE EC_LUN   , ONLY : NULERR

      IMPLICIT NONE
#include "abort1.intfb.h"
#include "wstream_strg.intfb.h"

      CHARACTER(LEN=1), INTENT(IN) :: CT 
      INTEGER(KIND=JWIM), INTENT(OUT) :: IGRIB_HANDLE
      INTEGER, INTENT(IN), OPTIONAL :: NGRIBV
      LOGICAL, INTENT(IN), OPTIONAL :: LLCREATE
      INTEGER(KIND=JWIM) , INTENT(IN), OPTIONAL :: NBITSPERVALUE


      INTEGER(KIND=JWIM) :: IC, JC, KST,JSN, KK, MM
      INTEGER(KIND=JWIM) :: ICLASS, ICENTRE, ISPEC2TAB
      INTEGER(KIND=JWIM) :: IREPR, IRESFLAGS
      INTEGER(KIND=JWIM) :: IGRIB_VERSION, IBITSPERVALUE, IMTG2
      INTEGER(KIND=JWIM) :: IDIRSCALING, IFRESCALING
      INTEGER(KIND=JWIM) :: NJ
      INTEGER(KIND=JWIM) :: KSYSNB, KMETNB, KREFDATE
      INTEGER(KIND=JWIM) :: IDUM, IRET 
      INTEGER(KIND=JWIM) :: IGRIB_VERSION_IFS, IGRIB_HANDLE_IFS
      INTEGER(KIND=JWIM) :: ITHETA(NANG)
      INTEGER(KIND=JWIM) :: IFREQ(NFRE_RED)
      INTEGER(KIND=JWIM) :: IFS_STREAM
      INTEGER(KIND=JWIM), DIMENSION(:), ALLOCATABLE :: PL

      REAL(KIND=JPHOOK) :: ZHOOK_HANDLE
      REAL(KIND=JWRU) :: RMOEAP
      REAL(KIND=JWRB) :: ZTHETA(NANG)
      REAL(KIND=JWRB) :: ZFREQ(NFRE_RED)
      REAL(KIND=JWRB), ALLOCATABLE :: SCFR(:), SCTH(:)

! The following must NOT be changed from a 4 byte real
      REAL(KIND=4) :: REAL4

      CHARACTER(LEN=96) :: CLWORD
      CHARACTER(LEN=2)   :: MARSFCTYPE
      CHARACTER(LEN=4)   :: CSTREAM

      LOGICAL :: LLCRT, LLMTG2DEFINED
      LOGICAL            :: LASTREAM
      LOGICAL            :: LLREGGG

!-------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('PRESET_WGRIB_TEMPLATE',0,ZHOOK_HANDLE)

      IF( PRESENT(NGRIBV) ) THEN
        IGRIB_VERSION = NGRIBV  
      ELSE
        IGRIB_VERSION = NGRIB_VERSION
      ENDIF

      IF( PRESENT(LLCREATE) ) THEN
        LLCRT = LLCREATE
      ELSE
        LLCRT = .FALSE. 
      ENDIF


      IF( PRESENT(NBITSPERVALUE) ) THEN
        IBITSPERVALUE = NBITSPERVALUE
      ELSEIF(CT.EQ."S") THEN
        IBITSPERVALUE = NGRBRESS
      ELSE
        IBITSPERVALUE = NGRBRESI
      ENDIF

      IF (.NOT. LGRHDIFS .OR. LLCRT) THEN
        IGRIB_HANDLE=-99
        IF ( IGRIB_VERSION == 1 ) THEN
          CALL IGRIB_NEW_FROM_SAMPLES(IGRIB_HANDLE,'gg_sfc_grib1')
          !!! see below : this is a limitation of grib1   !!!!
        ELSEIF ( IGRIB_VERSION == 2 ) THEN
          CALL IGRIB_NEW_FROM_SAMPLES(IGRIB_HANDLE,'gg_sfc_grib2')
        ELSE
          WRITE(IU06,*) ''
          WRITE(IU06,*) '*******************************************'
          WRITE(IU06,*) ' ERROR IN PRESET_WGRIB_TEMPLATE !!!!! '
          WRITE(IU06,*) ' UNKNOWN IGRIB_VERSION ', IGRIB_VERSION
          WRITE(IU06,*) '*******************************************'
          WRITE(IU06,*) ''
          CALL ABORT1
        ENDIF
      ELSE
        IF ( IGRIB_VERSION == 2 ) THEN
          CALL IGRIB_GET_VALUE(NGRIB_HANDLE_IFS2,'editionNumber',IGRIB_VERSION_IFS, KRET=IRET)
          IGRIB_HANDLE_IFS = NGRIB_HANDLE_IFS2
        ELSE
          CALL IGRIB_GET_VALUE(NGRIB_HANDLE_IFS,'editionNumber',IGRIB_VERSION_IFS, KRET=IRET)
          IGRIB_HANDLE_IFS = NGRIB_HANDLE_IFS
        ENDIF

        IF ( IGRIB_VERSION_IFS /= IGRIB_VERSION ) THEN
          WRITE(NULERR,*) ''
          WRITE(NULERR,*) '*************************************************************'
          WRITE(NULERR,*) ' ERROR IN PRESET_WGRIB_TEMPLATE !!!!! '
          WRITE(NULERR,*) ' IGRIB_VERSION_IFS is different than  IGRIB_VERSION !!!!'
          WRITE(NULERR,*) ' IGRIB_VERSION_IFS = ',IGRIB_VERSION_IFS
          WRITE(NULERR,*) ' IGRIB_VERSION     = ',IGRIB_VERSION
          WRITE(NULERR,*) ' For integral parameters, it can be changed in input namelist'
          WRITE(NULERR,*) ' See NGRIB_VERSION = ',NGRIB_VERSION
          WRITE(NULERR,*) '*************************************************************'
          WRITE(NULERR,*) ''
          CALL ABORT1
        ENDIF

        IGRIB_HANDLE=-99
        CALL IGRIB_CLONE(IGRIB_HANDLE_IFS,IGRIB_HANDLE)

      ENDIF

!     PRODUCT DEFINITION.
!     -------------------

      IF ( IGRIB_VERSION == 2 ) CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'discipline',10)


!     MODEL IDENTIFICATION.
      IF ( CLDOMAIN == 'g' ) THEN
        CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'generatingProcessIdentifier', IMDLGRBID_G)
      ELSE
        CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'generatingProcessIdentifier', IMDLGRBID_M)
      ENDIF

      IF ( IGRIB_VERSION == 1 ) THEN
        IF (.NOT.LNEWLVTP) THEN
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'levtype',102)
        ELSE
          ! if this change check wgribout and intwaminput.
          IF (CT == "S") THEN
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'levtype',212)
          ELSE
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'levtype',209)
          ENDIF
        ENDIF
      ENDIF

      CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'level',0)
      CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'typeOfLevel','surface')

!     DEFINE YOUR OWN LOCAL HEADER
!     -----------------------------
      IF (.NOT. LGRHDIFS .OR. LLCRT) THEN

        IF ( IGRIB_VERSION == 2 ) THEN
          ! Use latest tables version for the GRIB-2 samples, unless overridden
          IF (NGRIB_TABLES_VERSION == 0) THEN
            CALL IGRIB_GET_VALUE(IGRIB_HANDLE,'tablesVersionLatest',ISPEC2TAB)
          ELSE
            ISPEC2TAB = NGRIB_TABLES_VERSION
          ENDIF
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'tablesVersion',ISPEC2TAB)
        ENDIF

        IF (CT == "S") THEN
          IF ( IGRIB_VERSION == 1 ) THEN
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'localDefinitionNumber', 13)
            ! set localFlag to 3 to prevent use of offsetToEndOf4DvarWindow
            ! not used in uncoupled mode.
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'localFlag',3)
          ELSEIF ( IGRIB_VERSION == 2 ) THEN
            ! LOCAL MARS TABLE USED.
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'setLocalDefinition', 1)
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'localDefinitionNumber', 1)
            IF ( NTOTENS > 0 ) THEN
              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'productDefinitionTemplateNumber', NSPEC2TMPP)
            ELSE
              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'productDefinitionTemplateNumber', NSPEC2TMPD)
            ENDIF
          ENDIF
        ELSE
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'localDefinitionNumber', NLOCGRB)
        ENDIF

        ! EXPERIMENT VERSION
        CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'expver',YEXPVER)
        ! CLASS
        CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'class',YCLASS)
        ! TYPE
        CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'type',MARSTYPE)
        ! STREAM
        IF (ISTREAM > 0) THEN
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'stream',ISTREAM)
        ELSE
          WRITE(IU06,*) ''
          WRITE(IU06,*) '*******************************************'
          WRITE(IU06,*) ' ERROR IN PRESET_WGRIB_TEMPLATE !!!!! '
          WRITE(IU06,*) ' ISTREAM MUST ALWAYS BE SPECIFIED > 0 !!!' 
          WRITE(IU06,*) ' SEE INPUT NAMELIST wam_input' 
          WRITE(IU06,*) '*******************************************'
          WRITE(IU06,*) ''
          CALL ABORT1
        ENDIF

        IF ( IGRIB_VERSION == 1 .OR. ( IGRIB_VERSION == 2 .AND. NTOTENS > 0 )  ) THEN
          ! ENSEMBLE FORECAST NUMBER
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'perturbationNumber',NENSFNB)
          ! TOTAL ENSEMBLE FORECAST NUMBER
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'numberOfForecastsInEnsemble', NTOTENS)
        ENDIF

        IF (CT == "S") THEN
!         special case for spectra....

          IF ( IGRIB_VERSION == 1 ) THEN
!           (for seasonal or monthly forecast only)
            IF ( ISTREAM .EQ. 1082 .OR.                                   &
     &           ISTREAM .EQ. 1095 .OR.                                   &
     &           ISTREAM .EQ. 1203 .OR.                                   &
     &           ISTREAM .EQ. 1204 ) THEN
              KSYSNB=NSYSNB
              KMETNB=NMETNB
            ELSE
              KSYSNB=65535
              KMETNB=65535
            ENDIF
            ! SYSTEM NUMBER
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'systemNumber',KSYSNB)
            ! METHOD NUMBER
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'methodNumber',KMETNB)

            IF (ISTREAM == 1204 .OR.                                       &
     &          ISTREAM == 1078 .OR.                                       &
     &          ISTREAM == 1079 .OR.                                       &
     &          ISTREAM == 1084 .OR.                                       &
     &          ISTREAM == 1085                                            &
     &          ) THEN
              KREFDATE=IREFDATE
            ELSE
              KREFDATE=0 
            ENDIF
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'referenceDate',KREFDATE)

            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'climateDateFrom',0)
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'climateDateTo',0)
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'legBaseDate',0)
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'legBaseTime',0)
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'legNumber',0)
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'oceanAtmosphereCoupling',0)


          ELSEIF ( IGRIB_VERSION == 2 ) THEN
            IF ( ISTREAM .EQ. 1082 .OR.                                   &
     &           ISTREAM .EQ. 1095 .OR.                                   &
     &           ISTREAM .EQ. 1203 .OR.                                   &
     &           ISTREAM .EQ. 1204 ) THEN

              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'grib2LocalSectionNumber',30)

              KSYSNB=NSYSNB
              KMETNB=NMETNB
              ! SYSTEM NUMBER
              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'systemNumber',KSYSNB)
              ! METHOD NUMBER
              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'methodNumber',KMETNB)
            ENDIF

            IF (ISTREAM == 1204 .OR.                                       &
     &          ISTREAM == 1078 .OR.                                       &
     &          ISTREAM == 1079 .OR.                                       &
     &          ISTREAM == 1084 .OR.                                       &
     &          ISTREAM == 1085                                            &
     &          ) THEN

              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'grib2LocalSectionNumber',30)

              KREFDATE=IREFDATE
              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'referenceDate',KREFDATE)

              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'climateDateFrom',0)
              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'climateDateTo',0)
              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'legBaseDate',0)
              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'legBaseTime',0)
              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'legNumber',0)
              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'oceanAtmosphereCoupling',0)
            ENDIF

          ENDIF


        ELSEIF (NLOCGRB == 18 ) THEN
          ! MULTI ANALYSIS ENSEMBLE RUNS
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'modelIdentifier','ECMF')
          IF (NCONSENSUS == 0) THEN
            ! Data from one centre
            IF (NDWD == 1) THEN
              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'origin',78)
            ELSEIF (NMFR == 1) THEN
              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'origin',85)
            ELSEIF (NNCEP == 1) THEN
              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'origin',7)
            ELSEIF (NUKM == 1) THEN
              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'origin',74)
            ENDIF
          ELSE
            ! Consensus analysis (always includes ECMWF)
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'origin',255)
            ICENTRE=1
            CLWORD='ECMF'
            IF (NDWD == 1) THEN
              ICENTRE=ICENTRE+1
              CLWORD=CLWORD//'EDZW'
            ENDIF
            IF (NMFR == 1) THEN
              ICENTRE=ICENTRE+1
              CLWORD=CLWORD//'LFPW'
            ENDIF
            IF (NNCEP == 1) THEN
             ICENTRE=ICENTRE+1
             CLWORD=CLWORD//'KWBC'
            ENDIF
            IF (NUKM == 1) THEN
             ICENTRE=ICENTRE+1
             CLWORD=CLWORD//'EGRR'
            ENDIF
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'consensusCount',ICENTRE)
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'ccccIdentifiers',CLWORD(1:4*ICENTRE))
          ENDIF
        ELSEIF (NLOCGRB == 15 ) THEN
!         SEASONAL FORECASTS
          ! SYSTEM NUMBER
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'system',NSYSNB)
          ! METHOD NUMBER
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'method',NMETNB)
        ELSEIF (NLOCGRB == 23 ) THEN
!         Coupled atmospheric, wave and ocean means (with hindcast support)
          ! SYSTEM NUMBER
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'system',NSYSNB)
          ! METHOD NUMBER
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'method',NMETNB)
          ! REFERENCE DATE
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'refdate',IREFDATE)
        ELSEIF (NLOCGRB == 26 ) THEN
!         EPS or DETERMINISTIC HINDCASTS
          ! REFERENCE DATE
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'referenceDate',IREFDATE)
        ENDIF

      ELSE

!     USES GRIB HEADER INFORMATION FROM THE IFS COUPLING
!     --------------------------------------------------

        IF (CT == "S") THEN
          IF ( IGRIB_VERSION == 1 ) THEN
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'localDefinitionNumber', 13)
          ELSEIF ( IGRIB_VERSION == 2 ) THEN
            IF ( NTOTENS > 0 ) THEN
              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'productDefinitionTemplateNumber', NSPEC2TMPP)
            ELSE
              CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'productDefinitionTemplateNumber', NSPEC2TMPD)
            ENDIF
          ENDIF

          IF ( IGRIB_VERSION == 1 ) THEN
            CALL IGRIB_GET_VALUE(IGRIB_HANDLE_IFS,'offsetToEndOf4DvarWindow',IDUM, KRET=IRET)
            ! set localFlag to 3 to prevent use of offsetToEndOf4DvarWindow
            ! if not used in the IFS template.
            IF (IRET /= 0) CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'localFlag',3)

            CALL IGRIB_GET_VALUE(IGRIB_HANDLE_IFS,'systemNumber', IDUM, KRET=IRET)
            IF (IRET /= 0) THEN
               KSYSNB=65535
               CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'systemNumber', KSYSNB)
            ENDIF
            CALL IGRIB_GET_VALUE(IGRIB_HANDLE_IFS,'methodNumber', IDUM, KRET=IRET)
            IF (IRET /= 0) THEN
               KMETNB=65535
               CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'methodNumber',KMETNB)
            ENDIF
            CALL IGRIB_GET_VALUE(IGRIB_HANDLE_IFS,'referenceDate', IDUM, KRET=IRET) 
            IF (IRET /= 0) THEN
               KREFDATE=0 
               CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'referenceDate',KREFDATE)
            ENDIF

            CALL IGRIB_GET_VALUE(IGRIB_HANDLE_IFS,'climateDateFrom', IDUM, KRET=IRET)
            IF (IRET /= 0) CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'climateDateFrom',0)

            CALL IGRIB_GET_VALUE(IGRIB_HANDLE_IFS,'climateDateTo', IDUM, KRET=IRET)
            IF (IRET /= 0) CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'climateDateTo',0)

            CALL IGRIB_GET_VALUE(IGRIB_HANDLE_IFS,'legBaseDate', IDUM, KRET=IRET)
            IF (IRET /= 0) CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'legBaseDate',0)

            CALL IGRIB_GET_VALUE(IGRIB_HANDLE_IFS,'legBaseTime', IDUM, KRET=IRET)
            IF (IRET /= 0) CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'legBaseTime',0)

            CALL IGRIB_GET_VALUE(IGRIB_HANDLE_IFS,'legNumber', IDUM, KRET=IRET)
            IF (IRET /= 0) CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'legNumber',0)

            CALL IGRIB_GET_VALUE(IGRIB_HANDLE_IFS,'oceanAtmosphereCoupling', IDUM, KRET=IRET)
            IF (IRET /= 0) CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'oceanAtmosphereCoupling',0) 

          ENDIF

        ENDIF

!       Legacy wave streams apply to GRIB1 and pre-MTG2 GRIB2 (including CY50R1).
!       Post-MTG2 GRIB2 retains the atmospheric stream, whose schema accepts timespan.
!       Query the wave handle after setting its generatingProcessIdentifier above.
        IMTG2 = 0
        IF (IGRIB_VERSION == 2 .AND. .NOT.LNEWLVTP) THEN
!         Older ecCodes versions do not define MTG2Switch and use legacy encoding.
          CALL IGRIB_IS_DEFINED(IGRIB_HANDLE,'MTG2Switch',LLMTG2DEFINED)
          IF (LLMTG2DEFINED) THEN
            CALL IGRIB_GET_VALUE(IGRIB_HANDLE,'MTG2Switch',IMTG2,KRET=IRET)
            IF (IRET /= 0) THEN
              WRITE(IU06,*) ' ERROR IN PRESET_WGRIB_TEMPLATE: CANNOT READ MTG2Switch ', IRET
              CALL ABORT1
            ENDIF
          ENDIF
        ENDIF

        CALL IGRIB_GET_VALUE(IGRIB_HANDLE_IFS,'stream',IFS_STREAM)
        IF (.NOT.LNEWLVTP .AND. IMTG2 == 0) THEN
!         GET ISTREAM THAT CORRESPONDS TO IFS_STREAM
          CALL WSTREAM_STRG(IFS_STREAM, CSTREAM, NENSFNB, NTOTENS,       &
     &                      MARSFCTYPE, ISTREAM, LASTREAM) 
          IF (CSTREAM == '****') THEN
            WRITE(IU06,*) '*****************************************'
            WRITE(IU06,*) ''
            WRITE(IU06,*) ' ERROR IN PRESET_WGRIB_TEMPLATE !!!!'
            WRITE(IU06,*) ' IFS STREAM UNKNOWN '
            WRITE(IU06,*) ' INPUT ISTREAM = ', IFS_STREAM
            WRITE(IU06,*) ' BUT NOT DEFINED IN WSTREAM_STRG !!!!'
            WRITE(IU06,*) ''
            WRITE(IU06,*) '*****************************************'
            CALL ABORT1
          ENDIF
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'stream',ISTREAM)
        ENDIF

      ENDIF


!     SPECIFIC ENTRIES FOR SPECTRAL DATA
      IF (CT == "S") THEN

        IF ( IGRIB_VERSION == 1 ) THEN

          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'numberOfDirections',NANG)
          IDIRSCALING = 1000
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'directionScalingFactor',IDIRSCALING)
          ALLOCATE(SCTH(NANG))
          DO KK=1,NANG
             SCTH(KK)=NINT(TH(KK)*IDIRSCALING*DEG)
          ENDDO
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'scaledDirections',SCTH)
          DEALLOCATE(SCTH)

          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'numberOfFrequencies',NFRE_RED)
          IFRESCALING = 1000000
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'frequencyScalingFactor',IFRESCALING)
          ALLOCATE(SCFR(NFRE_RED))
          DO MM=1,NFRE_RED
            SCFR(MM)=NINT(FR(MM)*IFRESCALING)
          ENDDO
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'scaledFrequencies',SCFR)
          DEALLOCATE(SCFR)


!         LEGACY FROM WHEM SPECTRA WERE OUPUT AS PARAMETER 250 IN GRIB1:
          IF ( LL_GRID_SIMPLE_MATRIX .AND. IGRIB_VERSION == 1 ) THEN
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'additionalFlagPresent',1)
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'typeOfPacking', 'grid_simple_matrix')
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'NR',1)
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'NC',1)
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'NC1',NANG)
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'NC2',NFRE_RED)
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'physicalFlag1',1)
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'physicalFlag2',2)
            DO IC=1,NANG
              REAL4 = TH(IC)*DEG
!!!              ZTHETA(IC)=TRANSFER (REAL4, 1)
              ZTHETA(IC)=REAL4
            ENDDO
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'coefsFirst',ZTHETA)
            DO IC=1,NFRE_RED
              REAL4 = FR(IC)
!!!              ZFREQ(IC)=TRANSFER (REAL4, 1)
              ZFREQ(IC)=REAL4
            ENDDO
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'coefsSecond',ZFREQ)
          ENDIF

        ELSEIF ( IGRIB_VERSION == 2 ) THEN

          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'numberOfWaveDirections',NANG)
          IDIRSCALING = 2
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'scaleFactorOfWaveDirections',IDIRSCALING)
          ALLOCATE(SCTH(NANG))
          DO KK=1,NANG
             SCTH(KK)=NINT(TH(KK)*10**IDIRSCALING*DEG)
          ENDDO
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'scaledValuesOfWaveDirections',SCTH)
          DEALLOCATE(SCTH)

          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'numberOfWaveFrequencies',NFRE_RED)
          IFRESCALING = 6
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'scaleFactorOfWaveFrequencies',IFRESCALING)
          ALLOCATE(SCFR(NFRE_RED))
          DO MM=1,NFRE_RED
            SCFR(MM)=NINT(FR(MM)*10**IFRESCALING)
          ENDDO
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'scaledValuesOfWaveFrequencies',SCFR)
          DEALLOCATE(SCFR)

        ENDIF

      ENDIF

!     GEOGRAPHY

      IF (.NOT. LGRHDIFS .OR. LLCRT .OR. .NOT. LWCOUSAMEGRID ) THEN

        ! A GAUSSIAN GRID WITH THE SAME NUMBER OF POINTS ON EVERY LATITUDE IS
        ! A REGULAR (FULL) GAUSSIAN GRID AND IS ENCODED AS SUCH, WHATEVER IRGG SAYS.
        ! THE EXCEPTION IS WHEN THE GRID DEFINITION FILES ARE CREATED (LLCRT):
        ! IRGG IS DERIVED FROM THEIR gridType WHEN THEY ARE READ BACK (SEE
        ! WVGETGRIDINFO) AND IT SELECTS CODE PATHS IN THE PROPAGATION, SO THEIR
        ! LABELLING IS LEFT UNCHANGED.
        LLREGGG = .FALSE.
        IF ( IQGAUSS == 1 ) THEN
          IF ( IRGG == 0 ) THEN
            LLREGGG = .TRUE.
          ELSEIF ( .NOT. LLCRT .AND. ALLOCATED(NLONRGG) ) THEN
            LLREGGG = ALL(NLONRGG(1:NGY) == NGX)
          ENDIF
        ENDIF

        IF ( LLREGGG ) THEN
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'gridType','regular_gg')
          IF ( IGRIB_VERSION == 1 ) THEN
            IREPR=4
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'dataRepresentationType',IREPR)
          ENDIF
        ELSEIF ( IQGAUSS == 1 ) THEN
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'gridType','reduced_gg')
          IF ( IGRIB_VERSION == 1 ) THEN
            IREPR=4
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'dataRepresentationType',IREPR)
          ENDIF
        ELSE
          IF (IRGG == 0) THEN
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'gridType','regular_ll')
          ELSE
            CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'gridType','reduced_ll')
          ENDIF
        ENDIF


        ! NUMBER OF POINTS ALONG A MERIDIAN
        IF ( CLDOMAIN == 'g' .AND. IQGAUSS /= 1 ) THEN 
          NJ = NINT(180.0_JWRU/DXDELLA) + 1
        ELSE
          NJ = NGY
        ENDIF
        CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'Nj',NJ)
        IF ( IQGAUSS == 1 ) THEN
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'N',NJ/2)
        ENDIF

        ! NUMBER OF POINTS PER LATITUDE
        IF (IRGG == 0 .OR. LLREGGG) THEN
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'Ni',NGX)
        ELSE
          ALLOCATE(PL(NJ))
          PL(:)=0
          IF ( CLDOMAIN == 'g' .AND. IQGAUSS /= 1 ) THEN 
            KST = NINT((90.0_JWRU - DAMONOP ) / DXDELLA)
          ELSE
            KST = 0
          ENDIF
          DO JC = 1, NGY
            JSN=NGY-JC+1
            PL(JC+KST) = NLONRGG(JSN)
          ENDDO
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'pl',PL)
          DEALLOCATE(PL)
        ENDIF

!       RESOLUTION AND COMPONENT FLAGS
        IF ( LLREGGG ) THEN
          ! i DIRECTION INCREMENT GIVEN
          IF ( IGRIB_VERSION == 1 ) THEN
            IRESFLAGS=128
          ELSE
            IRESFLAGS=32
          ENDIF
        ELSEIF ( IQGAUSS == 1 ) THEN
          IRESFLAGS=0
        ELSE
          IRESFLAGS=128
        ENDIF
        CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'resolutionAndComponentFlags',IRESFLAGS)

        ! LATITUDE OF THE FIRST GRID POINT
        IF ( CLDOMAIN == 'g' .AND. IQGAUSS /= 1 ) THEN
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'latitudeOfFirstGridPointInDegrees',90.)
        ELSE
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'latitudeOfFirstGridPointInDegrees',DAMONOP)
        ENDIF

        ! LONGITUDE OF ORIGIN (WEST -)
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'longitudeOfFirstGridPointInDegrees',DAMOWEP)

        ! LATITUDE OF THE LAST GRID POINT
        IF ( CLDOMAIN == 'g' .AND. IQGAUSS /= 1 ) THEN
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'latitudeOfLastGridPointInDegrees',-90.)
        ELSE
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'latitudeOfLastGridPointInDegrees',DAMOSOP)
        ENDIF

        ! LONGITUDE OF EXTREME POINT (EAST)
        IF ( IQGAUSS /= 1 ) THEN
          RMOEAP = DAMOEAP
        ELSE
          IF ( IGRIB_VERSION == 1 ) THEN
            !!! this is a limitation of grib1   !!!!
            RMOEAP = REAL(INT(1000._JWRU*DAMOEAP),JWRU)/1000._JWRU
          ELSE
            RMOEAP = DAMOEAP
          ENDIF
        ENDIF
        CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'longitudeOfLastGridPointInDegrees',RMOEAP)

        ! LONGITUDE INCREMENT
        IF (IRGG == 0 .OR. LLREGGG) THEN
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'iDirectionIncrementInDegrees',DXDELLO)
        ENDIF

        ! LATITUDE INCREMENT
        IF ( IQGAUSS /= 1 ) THEN 
          CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'jDirectionIncrementInDegrees',DXDELLA)
        ENDIF

      ENDIF


      ! BITMAP PRESENT:
      CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'bitmapPresent',1)

      ! MISSING DATA VALUE FOR REAL
      CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'missingValue',ZMISS)

      ! Number of bits used for each encoded value
      CALL IGRIB_SET_VALUE(IGRIB_HANDLE,'bitsPerValue', IBITSPERVALUE)

      ! TOTAL NUMBER OF GRID POINTS FOR ENCODING.
      IF (IRGG == 1) THEN
        NTENCODE=0
        DO JC=1,NGY
          NTENCODE=NTENCODE+NLONRGG(JC)
        ENDDO
      ELSE
        NTENCODE=NJ*NGX
      ENDIF

IF (LHOOK) CALL DR_HOOK('PRESET_WGRIB_TEMPLATE',1,ZHOOK_HANDLE)

END SUBROUTINE PRESET_WGRIB_TEMPLATE 
