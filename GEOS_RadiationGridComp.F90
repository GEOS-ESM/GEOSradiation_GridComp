
!  $Id$

#include "MAPL_Generic.h"

module GEOS_RadiationGridCompMod

!BOP

! !MODULE: GEOS_RadiationGridCompMod--Container for atmospheric radiation calculations

! !DESCRIPTION: A Composite MAPL/ESMF gridded component (GC) containing the
!    longwave and shortwave radiation GCs. It is intended as a container
!    for the ESMF/MAPL Solar and Irrad gridded components used in GEOS-5.
!    In SetServices, it creates one instance of each of its two children
!    (SOLAR and IRRAD) Its Run method combines results from the children to produce
!    total radiative exports. \newline
!
!  It follows the standard rules for composite ESMF/MAPL GCs.
!  It passes the ESMF grid that appears in the
!  gridded component to both children and all their Imports
!  and Exports are assumed to be on this grid. The grid must
!  be present in the GC and properly initialized before Initialize
!  is called, since {\tt GEOS\_RadiationGridCompMod} has its own 
!  explicitly declared Import state variables. \newline
!
!  The restrictions on the grid are that it be 3-dimensional
!  with two horizontal and one vertical dimension and
!  with only the horizontal dimensions decomposed. The vertical dimension
!  is also assumed to the the third dimension of the Fortran arrays and
!  is indexed from the top down. No particular vertical coordinate is assumed,
!  rather the 3-dimensional field of air pressure at the layer interfaces is 
!  a required Import. \newline
!
!  This module contains only SetServices, Initialize, and Run methods. 
!  The Finalize method
!  being defaulted to the MAPL\_Generic version. 
!  The SetServices method is the only public
!  entity. There are no public types or data. \newline
!  \newline
!
! !USES:

  use ESMF
  use MAPL
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite

  use GEOS_SolarGridCompMod,  only : solarSetServices  => SetServices
  use GEOS_IrradGridCompMod,  only : irradSetServices  => SetServices
  use GEOS_SatsimGridCompMod, only : satsimSetServices => SetServices

  implicit none
  private

! !PUBLIC MEMBER FUNCTIONS:

  public SetServices

!EOP

  integer ::          SOL
  integer ::          IRR
  integer ::          STM

   contains

!BOP

! !IROUTINE: SetServices -- Sets ESMF services for this component

! !INTERFACE:

  subroutine SetServices ( GC, RC )

! !ARGUMENTS:

    type(ESMF_GridComp), intent(INOUT) :: GC  ! gridded component
    integer, optional                  :: RC  ! return code

! !DESCRIPTION:  
!
!  {\tt GEOS\_RadiationGridCompMod} registers Initialize and  Run methods with ESMF. 
!  The Finalize method
!  being defaulted to the MAPL\_Generic version and automatically
!  registered by MAPL\_GenericSetServices. 
!  SetServices registers the two children (SOLAR and IRRAD) with MAPL.
! \newline
!
!  Fields in its Import and Export states that are needed or produced by
!  the component are explicitly
!  registered in SetServices and are described in tables in this documentation.
!  The Import and Export States may also contain fields implicitly
!  inherited from the from the children.
!  Finally, a number of child exports are ``promoted'' to be
!  explicit Exports of {\tt GEOS\_RadiationGridCompMod}.  \newline
!
!  {\tt GEOS\_RadiationGridCompMod} has no Internal state.  \newline
!
! 

!EOP

! ErrLog Variables

    character(len=ESMF_MAXSTR)              :: IAm
    integer                                 :: STATUS
    character(len=ESMF_MAXSTR)              :: COMP_NAME
    integer                                 :: USE_SATSIM
    integer                                 :: USE_SATSIM_ISCCP
    integer                                 :: USE_SATSIM_MODIS
    integer                                 :: USE_SATSIM_RADAR
    integer                                 :: USE_SATSIM_LIDAR
    integer                                 :: USE_SATSIM_MISR

! Locals

    integer                                 :: I
    type (MAPL_MetaComp),      pointer      :: MAPL
    integer                                 :: DO_OBIO

! Begin...

! Get my name and set-up traceback handle
! ---------------------------------------

    call ESMF_GridCompGet ( GC, name=COMP_NAME, RC=STATUS )
    VERIFY_(STATUS)
    Iam = trim(COMP_NAME) // 'SetServices'


! Get my MAPL_Generic state
!--------------------------

    call MAPL_GetObjectFromGC ( GC, MAPL, RC=STATUS)
    VERIFY_(STATUS)

! Set the Run entry point
! -----------------------

    call MAPL_GridCompSetEntryPoint ( GC, ESMF_METHOD_INITIALIZE,  Initialize, RC=status )
    VERIFY_(STATUS)
    call MAPL_GridCompSetEntryPoint ( GC, ESMF_METHOD_RUN,  Run, RC=STATUS)
    VERIFY_(STATUS)

    SOL = MAPL_AddChild(GC, NAME='SOLAR', SS=solarSetServices, RC=STATUS)
    VERIFY_(STATUS)
    IRR = MAPL_AddChild(GC, NAME='IRRAD', SS=irradSetServices, RC=STATUS)
    VERIFY_(STATUS)

    call MAPL_GetResource(MAPL,USE_SATSIM,LABEL="USE_SATSIM:",default=0,   RC=STATUS)
    VERIFY_(STATUS)
    
    call MAPL_GetResource(MAPL,USE_SATSIM_ISCCP,LABEL="USE_SATSIM_ISCCP:",default=0,   RC=STATUS)
    VERIFY_(STATUS)
    
    call MAPL_GetResource(MAPL,USE_SATSIM_MODIS,LABEL="USE_SATSIM_MODIS:",default=0,   RC=STATUS)
    VERIFY_(STATUS)
    
    call MAPL_GetResource(MAPL,USE_SATSIM_RADAR,LABEL="USE_SATSIM_RADAR:",default=0,   RC=STATUS)
    VERIFY_(STATUS)
    
    call MAPL_GetResource(MAPL,USE_SATSIM_LIDAR,LABEL="USE_SATSIM_LIDAR:",default=0,   RC=STATUS)
    VERIFY_(STATUS)
    
    call MAPL_GetResource(MAPL,USE_SATSIM_MISR,LABEL="USE_SATSIM_MISR:",default=0,   RC=STATUS)
    VERIFY_(STATUS)

    ! Decide if should make OBIO exports    

    call MAPL_GetResource ( MAPL, DO_OBIO, Label="USE_OCEANOBIOGEOCHEM:",DEFAULT=0, RC=STATUS)
    VERIFY_(STATUS)
   
! set use_satsim if anything is toggled
 
   USE_SATSIM = USE_SATSIM + USE_SATSIM_ISCCP + USE_SATSIM_MODIS + USE_SATSIM_RADAR + USE_SATSIM_LIDAR + USE_SATSIM_MISR 

   if (USE_SATSIM > 0 ) then
       STM = MAPL_AddChild(GC, NAME='SATSIM', SS=satsimSetServices, RC=STATUS)
       VERIFY_(STATUS)
   end if    

! Set the state variable specs.
! -----------------------------

!BOS

! !IMPORT STATE:

     call MAPL_AddImportSpec(GC,                             &
        SHORT_NAME         = 'PLEINST',                           &
        LONG_NAME          = 'air_pressure',                      &
        UNITS              = 'Pa',                                &
        DIMS               = MAPL_DimsHorzVert,                   &
        VLOCATION          = MAPL_VLocationEdge,                  &
                                                       RC=STATUS  )
     VERIFY_(STATUS)

! !EXPORT STATE:

    call MAPL_AddExportSpec ( GC,                                   &
         SHORT_NAME = 'MLRADSW',                                    &
         LONG_NAME  = 'air_temperature_tendency_due_to_ml_shortwave', &
         UNITS      = 'K s-1',                                      &
         DIMS       = MAPL_DimsHorzVert,                            &
         VLOCATION  = MAPL_VLocationCenter,                         &
                                                              RC=STATUS )
    VERIFY_(STATUS)

        call MAPL_AddExportSpec ( GC,                                      &
         SHORT_NAME = 'MLRADLW',                                       &
         LONG_NAME  = 'air_temperature_tendency_due_to_ml_longwave',   &
         UNITS      = 'K s-1',                                         &
         DIMS       = MAPL_DimsHorzVert,                               &
         VLOCATION  = MAPL_VLocationCenter,                            &
                                                              RC=STATUS )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC,                                      &
         SHORT_NAME = 'MLRADJH',                                       &
         LONG_NAME  = 'air_temperature_tendency_due_to_ml_joule_heating', &
         UNITS      = 'K s-1',                                         &
         DIMS       = MAPL_DimsHorzVert,                               &
         VLOCATION  = MAPL_VLocationCenter,                            &
                                                              RC=STATUS )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC,                                   &
         SHORT_NAME = 'RADSWMLT',                                    &
         LONG_NAME  = 'air_temperature_tendency_due_to_blended_geos_mlt_shortwave', &
         UNITS      = 'K s-1',                                       &
         DIMS       = MAPL_DimsHorzVert,                             &
         VLOCATION  = MAPL_VLocationCenter,                          &
                                                              RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC,                                   &
         SHORT_NAME = 'RADLWMLT',                                    &
         LONG_NAME  = 'air_temperature_tendency_due_to_blended_geos_mlt_longwave', &
         UNITS      = 'K s-1',                                       &
         DIMS       = MAPL_DimsHorzVert,                             &
         VLOCATION  = MAPL_VLocationCenter,                          &
                                                              RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC,                                   &
         SHORT_NAME = 'DTDT',                                            &
         LONG_NAME  = 'pressure_weighted_air_temperature_tendency_due_to_radiation',&
         UNITS      = 'Pa K s-1',                                        &
         DIMS       = MAPL_DimsHorzVert,                                 &
         VLOCATION  = MAPL_VLocationCenter,                              &
                                                              RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC,                                   &
         SHORT_NAME = 'RADLW',                                           &
         LONG_NAME  = 'air_temperature_tendency_due_to_longwave',        &
         UNITS      = 'K s-1',                                           &
         DIMS       = MAPL_DimsHorzVert,                                 &
         VLOCATION  = MAPL_VLocationCenter,                              &
                                                              RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC,                                   &
         SHORT_NAME = 'RADSW',                                           &
         LONG_NAME  = 'air_temperature_tendency_due_to_shortwave',       &
         UNITS      = 'K s-1',                                           &
         DIMS       = MAPL_DimsHorzVert,                                 &
         VLOCATION  = MAPL_VLocationCenter,                              &
                                                              RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC,                                   &
         SHORT_NAME = 'RADLWC',                                          &
         LONG_NAME  = 'air_temperature_tendency_due_to_longwave_for_clear_skies',&
         UNITS      = 'K s-1',                                           &
         DIMS       = MAPL_DimsHorzVert,                                 &
         VLOCATION  = MAPL_VLocationCenter,                              &
                                                              RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC,                                   &
         SHORT_NAME = 'RADSWC',                                          &
         LONG_NAME  = 'air_temperature_tendency_due_to_shortwave_for_clear_skies',&
         UNITS      = 'K s-1',                                           &
         DIMS       = MAPL_DimsHorzVert,                                 &
         VLOCATION  = MAPL_VLocationCenter,                              &
                                                              RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC,                                   &
         SHORT_NAME = 'RADSWNA',                                         &
         LONG_NAME  = 'air_temperature_tendency_due_to_shortwave_no_aerosol', &
         UNITS      = 'K s-1',                                           &
         DIMS       = MAPL_DimsHorzVert,                                 &
         VLOCATION  = MAPL_VLocationCenter,                              &
                                                              RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC,                                   &
         SHORT_NAME = 'RADLWCNA',                                        &
         LONG_NAME  = 'air_temperature_tendency_due_to_longwave_for_clear_skies_no_aerosol',&
         UNITS      = 'K s-1',                                           &
         DIMS       = MAPL_DimsHorzVert,                                 &
         VLOCATION  = MAPL_VLocationCenter,                              &
                                                              RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC,                                   &
         SHORT_NAME = 'RADSWCNA',                                        &
         LONG_NAME  = 'air_temperature_tendency_due_to_shortwave_for_clear_skies_no_aerosol',&
         UNITS      = 'K s-1',                                           &
         DIMS       = MAPL_DimsHorzVert,                                 &
         VLOCATION  = MAPL_VLocationCenter,                              &
                                                              RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC,                                   &
         SHORT_NAME = 'RADSRF',                                          &
         LONG_NAME  = 'net_downwelling_radiation_at_surface',            &
         UNITS      = 'W m-2',                                           &
         DIMS       = MAPL_DimsHorzOnly,                                 &
         VLOCATION  = MAPL_VLocationNone,                                &
                                                              RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC,                                   &
         SHORT_NAME = 'ALW',                                             &
         LONG_NAME  = 'linearization_of_surface_upwelling_longwave_flux',&
         UNITS      = 'W m-2',                                           &
         DIMS       = MAPL_DimsHorzOnly,                                 &
         VLOCATION  = MAPL_VLocationNone,                                &
                                                              RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC,                                   &
         SHORT_NAME = 'BLW',                                             &
         LONG_NAME  = 'linearization_of_surface_upwelling_longwave_flux',&
         UNITS      = 'W m-2 K-1',                                       &
         DIMS       = MAPL_DimsHorzOnly,                                 &
         VLOCATION  = MAPL_VLocationNone,                                &
                                                              RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'DRPAR',                                           &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'DFPAR',                                           &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'DRNIR',                                           &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'DFNIR',                                           &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'DRUVR',                                           &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'DFUVR',                                           &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'DRPARN',                                          &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'DFPARN',                                          &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'DRNIRN',                                          &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'DFNIRN',                                          &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'DRUVRN',                                          &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'DFUVRN',                                          &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'FCLD',                                            &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                            &
         SHORT_NAME =  'TAUCLI',                                         &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

        call MAPL_AddExportSpec ( GC   ,                            &
         SHORT_NAME =  'TAUCLW',                                         &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'LWS',                                             &
         CHILD_ID = IRR,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'LWS0',                                            &
         CHILD_ID = IRR,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'CLDTT',                                           &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'ALBEDO',                                          &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    if (DO_OBIO/=0) then
       call MAPL_AddExportSpec ( GC   ,                                &
           SHORT_NAME = 'DROBIO',                                          &
           CHILD_ID = SOL,                                                 &
           RC=STATUS  )
       VERIFY_(STATUS)

       call MAPL_AddExportSpec ( GC   ,                                &
           SHORT_NAME = 'DFOBIO',                                          &
           CHILD_ID = SOL,                                                 &
           RC=STATUS  ) 
       VERIFY_(STATUS)
    end if

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'FSWBAND',                                         &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

    call MAPL_AddExportSpec ( GC   ,                                &
         SHORT_NAME = 'FSWBANDNA',                                       &
         CHILD_ID = SOL,                                                 &
         RC=STATUS  )
    VERIFY_(STATUS)

!EOS

! Set internal connections between the children`s IMPORTS and EXPORTS
! -------------------------------------------------------------------

!!BOP

! !CONNECTIONS:

! Solar imports
!-------------------

   if (USE_SATSIM > 0 ) then
    call MAPL_AddConnectivity ( GC,                                &
         SHORT_NAME  = (/ 'MCOSZ' /),                              &
         DST_ID      =  STM,                                       &
         SRC_ID      =  SOL,                                       &
                                                        RC=STATUS  )
    VERIFY_(STATUS)
    endif

!!EOP


! Set generic init and final methods for us and for our children
! --------------------------------------------------------------

    call MAPL_GenericSetServices    ( gc, RC=STATUS)
    VERIFY_(STATUS)

    RETURN_(ESMF_SUCCESS)

  end subroutine SetServices


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! !IROUTINE: Initialize -- Initialize method for the composite SuperDyn Gridded Component

! !INTERFACE:

  subroutine Initialize ( GC, IMPORT, EXPORT, CLOCK, RC )

! !USES:
  use cloud_condensate_inhomogeneity, only: set_inhomogeneity
  use cloud_subcol_gen, only : initialize_cloud_subcol_gen, &
    def_aam1, def_aam2, def_aam30, def_aam4, &
    def_ram1, def_ram2, def_ram30, def_ram4

! !ARGUMENTS:

  type(ESMF_GridComp), intent(inout) :: GC     ! Gridded component 
  type(ESMF_State),    intent(inout) :: IMPORT ! Import state
  type(ESMF_State),    intent(inout) :: EXPORT ! Export state
  type(ESMF_Clock),    intent(inout) :: CLOCK  ! The clock
  integer, optional,   intent(  out) :: RC     ! Error code

! !DESCRIPTION: 
!
!  A component specific Initialize is present to deal with Aerosols.
!  This should be done away with when a better treatment of 
!  aerosol optical properties.
!  The Aerosol optical tables are currently in a global module
!  shared by the two children; these are initialized here. 

!EOP

! ErrLog Variables

  character(len=ESMF_MAXSTR)          :: IAm
  integer                             :: STATUS
  character(len=ESMF_MAXSTR)          :: COMP_NAME

! Local derived type aliases

  type (MAPL_MetaComp),      pointer  :: MAPL
! type (ESMF_State),         pointer  :: GIM(:)
! type (ESMF_Config)                  :: CF

! Condensate inhomogeneity type from resource file

  integer :: ih

! Correlation length parameters from resource file

  real :: aam1, aam2, aam30, aam4
  real :: ram1, ram2, ram30, ram4

!=============================================================================

! Get the target components name and set-up traceback handle.
! -----------------------------------------------------------

    Iam = "Initialize"
    call ESMF_GridCompGet (GC, NAME=COMP_NAME, __RC__)  ! CONFIG=CF, __RC__)
    Iam = trim(COMP_NAME) // trim(Iam)

! Generic initialize
!-------------------

    call MAPL_GenericInitialize (GC, IMPORT, EXPORT, CLOCK, __RC__)

! Get my MAPL object
!-------------------

    call MAPL_GetObjectFromGC (GC, MAPL, __RC__)

! Start Total timer after generic initialize
!-------------------------------------------

    call MAPL_TimerOn (MAPL,"TOTAL")

! Get parameters from MAPL
!-------------------------

!   call MAPL_Get (MAPL, GIM=GIM, __RC__)

! Initialize module-level cloud generator details. Currently these are
! only used by RRTMG[P] SW and LW, so could make conditional on either
! RRTMG[P] SW or LW being used. Dont bother for now.
!---------------------------------------------------------------------

! Set up RRTMG[P] sub-gridscale condensate inhomogeneity tables
! ih == 0: homogeneous
! ih == 1: inhomogeneous, beta  distribution
! ih == 2: inhomogeneous, gamma distribution

    call MAPL_GetResource(MAPL,ih,LABEL="RAD_CONDENSATE_INHOMOGENEITY:",default=1,__RC__)
    call set_inhomogeneity(ih)

! Set RRTMG[P] cloud subcolumn generator correlation length parameters to non-default values
! from MAPL resource parameters. Comment out to just use defaults in module cloud_subcol_gen.

    call MAPL_GetResource(MAPL,aam1 ,LABEL="ADL_AM1:" ,default=def_aam1 ,__RC__)
    call MAPL_GetResource(MAPL,aam2 ,LABEL="ADL_AM2:" ,default=def_aam2 ,__RC__)
    call MAPL_GetResource(MAPL,aam30,LABEL="ADL_AM30:",default=def_aam30,__RC__)
    call MAPL_GetResource(MAPL,aam4 ,LABEL="ADL_AM4:" ,default=def_aam4 ,__RC__)
    call MAPL_GetResource(MAPL,ram1 ,LABEL="RDL_AM1:" ,default=def_ram1 ,__RC__)
    call MAPL_GetResource(MAPL,ram2 ,LABEL="RDL_AM2:" ,default=def_ram2 ,__RC__)
    call MAPL_GetResource(MAPL,ram30,LABEL="RDL_AM30:",default=def_ram30,__RC__)
    call MAPL_GetResource(MAPL,ram4 ,LABEL="RDL_AM4:" ,default=def_ram4 ,__RC__)
    call initialize_cloud_subcol_gen( &
      adl_am1=aam1, adl_am2=aam2, adl_am30=aam30, adl_am4=aam4, &
      rdl_am1=ram1, rdl_am2=ram2, rdl_am30=ram30, rdl_am4=ram4)

! All done
!---------

    call MAPL_TimerOff (MAPL,"TOTAL")
    RETURN_(ESMF_SUCCESS)

  end subroutine Initialize

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!BOP

! !IROUTINE: RUN -- Run method for the composite radiation component

! !INTERFACE:

subroutine RUN ( GC, IMPORT, EXPORT, CLOCK, RC )

! !ARGUMENTS:

  type(ESMF_GridComp),  intent(inout) :: GC     ! Gridded component 
  type(ESMF_State),     intent(inout) :: IMPORT ! Import state
  type(ESMF_State),     intent(inout) :: EXPORT ! Export state
  type(ESMF_Clock),     intent(inout) :: CLOCK  ! The clock
  integer, optional,    intent(  out) :: RC     ! Error code:

! !DESCRIPTION: Calls the run methods of solar and irrad and combines
!     their fluxes into a single pressure-weighted temperature tendency.
!  \newline
!
!  The Children's Run method is called with the Clock that appears in 
!  {\tt GEOS\_RadiationGridCompMod}'s Run method.
!  It assumes that, on every call to
!  their Run method,  both children update their Exports
!  to values consisten with the current time on that Clock. \newline
!
!  The code assumes a single Aerosol bundle will go to both
!  children. The bundle is passed to the children with a MAPL call. \newline
!
!EOP

! ErrLog Variables

  character(len=ESMF_MAXSTR)          :: IAm
  integer                             :: STATUS
  character(len=ESMF_MAXSTR)          :: COMP_NAME

! Local derived type aliases

  type (MAPL_MetaComp),  pointer  :: MAPL
  type (ESMF_State       ),  pointer  :: GEX(:  )
  
  integer                             :: I, L

!  Pointers to IR exports

  real, pointer, dimension(:,:  )     :: SFCEM
  real, pointer, dimension(:,:  )     :: DSFDTS
  real, pointer, dimension(:,:  )     :: TRD
  real, pointer, dimension(:,:,:)     :: FLW
  real, pointer, dimension(:,:,:)     :: FLWCLR
  real, pointer, dimension(:,:,:)     :: FLA

!  Pointers to SOLAR exports

  real, pointer, dimension(:,:,:)     :: FSW
  real, pointer, dimension(:,:,:)     :: FSWCLR
  real, pointer, dimension(:,:,:)     :: FSWNA
  real, pointer, dimension(:,:,:)     :: FSCNA  
 
!  Pointers to imports

  real, pointer, dimension(:,:,:)     :: PLE

!  Pointers to exports

  real, pointer, dimension(:,:,:)     :: DTDT
  real, pointer, dimension(:,:,:)     :: RADLW
  real, pointer, dimension(:,:,:)     :: RADSW
  real, pointer, dimension(:,:,:)     :: RADLWC
  real, pointer, dimension(:,:,:)     :: RADSWC
  real, pointer, dimension(:,:,:)     :: RADSWNA
  real, pointer, dimension(:,:,:)     :: RADLWCNA
  real, pointer, dimension(:,:,:)     :: RADSWCNA
  real, pointer, dimension(:,:  )     :: ALW
  real, pointer, dimension(:,:  )     :: BLW
  real, pointer, dimension(:,:  )     :: RADSRF

  real, pointer, dimension(:,:,:) :: MLRADSW
  real, pointer, dimension(:,:,:) :: MLRADLW
  real, pointer, dimension(:,:,:) :: MLRADJH

  real, pointer, dimension(:,:,:) :: RADLWMLT
  real, pointer, dimension(:,:,:) :: RADSWMLT

  real, allocatable :: DP(:,:,:)
  real, allocatable :: PMID_HPA(:,:,:)
  real, allocatable :: WGEOS_SW(:,:,:)
  real, allocatable :: WGEOS_LW(:,:,:)
  real, allocatable :: RADSW_GEOS(:,:,:)
  real, allocatable :: RADLW_GEOS(:,:,:)
  real, allocatable :: RADSW_BLEND(:,:,:)
  real, allocatable :: RADLW_BLEND(:,:,:)

  logical :: GEOS_MLT

  ! Runtime controls for the GEOS/ML radiation blending region.
  ! These are read from RC resources in pressure units [hPa].
  ! The upper boundary is the low-pressure / high-altitude side.
  ! The lower boundary is the high-pressure / low-altitude side.
  ! For p <= upper, use pure ML radiation.
  ! For p >= lower, use pure native GEOS radiation.
  real :: MLRAD_P_BOTTOM_HPA
  real :: MLRAD_SW_BLEND_UPPER_HPA
  real :: MLRAD_SW_BLEND_LOWER_HPA
  real :: MLRAD_LW_BLEND_UPPER_HPA
  real :: MLRAD_LW_BLEND_LOWER_HPA

  ! Independent scaling factors for the ML tendencies.
  real :: MLRAD_SW_SCALE
  real :: MLRAD_LW_SCALE

! ---

! Locals

  real, pointer, dimension(:,:,:)     :: DMI
  integer                             :: IM
  integer                             :: JM
  integer                             :: LM

!=============================================================================

! Begin... 

! Get the target components name and set-up traceback handle.
! -----------------------------------------------------------

    call ESMF_GridCompGet( GC, name=COMP_NAME, RC=STATUS )
    VERIFY_(STATUS)
    Iam = trim(COMP_NAME) // "Run"

! Get my internal MAPL_Generic state
!-----------------------------------

    call MAPL_GetObjectFromGC ( GC, MAPL, RC=STATUS)
    VERIFY_(STATUS)

! Start Total timer
!------------------

    call MAPL_TimerOn(MAPL,"TOTAL")

! Get parameters from generic state.
!-----------------------------------

    call MAPL_Get(MAPL,  &
         GEX=GEX,        &
         IM=IM, JM=JM, LM=LM,         &
                            RC=STATUS )
    VERIFY_(STATUS)

    ! Read the GEOS-MLT switch from AGCM.rc.
    call MAPL_GetResource( MAPL, GEOS_MLT,              &
         LABEL='GEOS_MLT:',                             &
         DEFAULT=.FALSE.,                               &
         RC=STATUS )
    VERIFY_(STATUS)

    ! Read the lower-pressure boundary of the valid ML radiation region.
    ! ML radiation may replace unphysical native GEOS tendencies only at
    ! pressures less than or equal to this value.
    call MAPL_GetResource(MAPL, MLRAD_P_BOTTOM_HPA, &
         LABEL="MLRAD_P_BOTTOM_HPA:", default=1.0, RC=STATUS)
    VERIFY_(STATUS)

    ! Read pressure bounds for the GEOS/ML radiation blend.
    ! Defaults are conservative for the extended MLT lid:
    !   p <= 0.1 hPa : pure ML radiation
    !   p >= 0.3 hPa : pure native GEOS radiation
    call MAPL_GetResource(MAPL, MLRAD_SW_BLEND_UPPER_HPA, &
         LABEL="MLRAD_SW_BLEND_UPPER_HPA:", default=0.1, RC=STATUS)
    VERIFY_(STATUS)

    call MAPL_GetResource(MAPL, MLRAD_SW_BLEND_LOWER_HPA, &
         LABEL="MLRAD_SW_BLEND_LOWER_HPA:", default=0.3, RC=STATUS)
    VERIFY_(STATUS)

    call MAPL_GetResource(MAPL, MLRAD_LW_BLEND_UPPER_HPA, &
         LABEL="MLRAD_LW_BLEND_UPPER_HPA:", default=0.1, RC=STATUS)
    VERIFY_(STATUS)

    call MAPL_GetResource(MAPL, MLRAD_LW_BLEND_LOWER_HPA, &
         LABEL="MLRAD_LW_BLEND_LOWER_HPA:", default=0.2, RC=STATUS)
    VERIFY_(STATUS)

    ! Read independent ML radiation scaling controls for GEOS-MLT only.
    if (GEOS_MLT) then
       call MAPL_GetResource(MAPL, MLRAD_SW_SCALE, &
            LABEL="MLRAD_SW_SCALE:", default=1.0, RC=STATUS)
       VERIFY_(STATUS)

       call MAPL_GetResource(MAPL, MLRAD_LW_SCALE, &
            LABEL="MLRAD_LW_SCALE:", default=1.0, RC=STATUS)
       VERIFY_(STATUS)
    end if

! Get pointers to exports
!------------------------

    call MAPL_GetPointer ( IMPORT, PLE    , 'PLEINST'  ,  RC=STATUS )
    VERIFY_(STATUS)

! Get pointers to exports
!------------------------

    call MAPL_GetPointer ( EXPORT, DTDT    , 'DTDT'    ,  RC=STATUS )
    VERIFY_(STATUS)
    call MAPL_GetPointer ( EXPORT, ALW     , 'ALW'     ,  RC=STATUS )
    VERIFY_(STATUS)
    call MAPL_GetPointer ( EXPORT, BLW     , 'BLW'     ,  RC=STATUS )
    VERIFY_(STATUS)
    call MAPL_GetPointer ( EXPORT, RADSRF  , 'RADSRF'  ,  RC=STATUS )
    VERIFY_(STATUS)
    call MAPL_GetPointer ( EXPORT, RADLW   , 'RADLW'   ,  RC=STATUS )
    VERIFY_(STATUS)
    call MAPL_GetPointer ( EXPORT, RADSW   , 'RADSW'   ,  RC=STATUS )
    VERIFY_(STATUS)
    call MAPL_GetPointer ( EXPORT, RADLWC  , 'RADLWC'  ,  RC=STATUS )
    VERIFY_(STATUS)
    call MAPL_GetPointer ( EXPORT, RADSWC  , 'RADSWC'  ,  RC=STATUS )
    VERIFY_(STATUS)
    call MAPL_GetPointer ( EXPORT, RADSWNA , 'RADSWNA' ,  RC=STATUS )
    VERIFY_(STATUS)
    call MAPL_GetPointer ( EXPORT, RADLWCNA, 'RADLWCNA',  RC=STATUS )
    VERIFY_(STATUS)
    call MAPL_GetPointer ( EXPORT, RADSWCNA, 'RADSWCNA',  RC=STATUS )
    VERIFY_(STATUS)
    if (GEOS_MLT) then
       call MAPL_GetPointer ( EXPORT, RADSWMLT, 'RADSWMLT', RC=STATUS )
       VERIFY_(STATUS)
       call MAPL_GetPointer ( EXPORT, RADLWMLT, 'RADLWMLT', RC=STATUS )
       VERIFY_(STATUS)
    end if

! Allocate children's exports that we need
!-----------------------------------------

    if (associated(RADSW) .or. associated(RADSWMLT) .or. &
        associated(DTDT) .or. associated(RADSRF)) then
       call MAPL_GetPointer ( GEX(SOL), FSW   , 'FSW'    ,  alloc=.TRUE.,RC=STATUS )
       VERIFY_(STATUS)
    end if

    if (associated(RADSWC)                            ) then
       call MAPL_GetPointer ( GEX(SOL), FSWCLR, 'FSC'    ,  alloc=.TRUE.,RC=STATUS )
       VERIFY_(STATUS)
    end if

    if (associated(RADLW) .or. associated(RADLWMLT) .or. &
       associated(DTDT) .or. associated(RADSRF)) then
       call MAPL_GetPointer ( GEX(IRR), FLW   , 'FLX'    ,  alloc=.TRUE.,RC=STATUS )
       VERIFY_(STATUS)
    end if

    if (associated(RADLWC)                            ) then
       call MAPL_GetPointer ( GEX(IRR), FLWCLR, 'FLC'    ,  alloc=.TRUE.,RC=STATUS )
       VERIFY_(STATUS)
    end if

    if (associated(RADSWNA) ) then
       call MAPL_GetPointer ( GEX(SOL), FSWNA , 'FSWNA'  ,  alloc=.TRUE.,RC=STATUS )
       VERIFY_(STATUS)
    end if

    if (associated(RADSWCNA)                          ) then
       call MAPL_GetPointer ( GEX(SOL), FSCNA,  'FSCNA'  ,  alloc=.TRUE.,RC=STATUS )
       VERIFY_(STATUS)
    end if

    if (associated(RADLWCNA)                          ) then
       call MAPL_GetPointer ( GEX(IRR), FLA   , 'FLA'    ,  alloc=.TRUE.,RC=STATUS )
       VERIFY_(STATUS)
    end if

    if (  associated(ALW   )  .or. associated(BLW     ) ) then
       call MAPL_GetPointer ( GEX(IRR), DSFDTS, 'DSFDTS0',  alloc=.TRUE.,RC=STATUS )
       VERIFY_(STATUS)
       call MAPL_GetPointer ( GEX(IRR), SFCEM , 'SFCEM0' ,  alloc=.TRUE.,RC=STATUS )
       VERIFY_(STATUS)
       call MAPL_GetPointer ( GEX(IRR), TRD   , 'TSREFF' ,  alloc=.TRUE.,RC=STATUS )
       VERIFY_(STATUS)
    end if

    ! Get ML radiation only for GEOS-MLT runs.
    if (GEOS_MLT .and. &
       (associated(DTDT) .or. associated(RADSWMLT) .or. associated(RADLWMLT))) then

       call MAPL_GetPointer ( GEX(SOL), MLRADSW, 'MLRADSW', alloc=.TRUE., RC=STATUS )
       VERIFY_(STATUS)

       call MAPL_GetPointer ( GEX(SOL), MLRADLW, 'MLRADLW', alloc=.TRUE., RC=STATUS )
       VERIFY_(STATUS)

       call MAPL_GetPointer ( GEX(SOL), MLRADJH, 'MLRADJH', alloc=.TRUE., RC=STATUS )
       VERIFY_(STATUS)
    end if

! Run the child components and their couplers
!--------------------------------------------

    call MAPL_TimerOff(MAPL,"TOTAL")
    call MAPL_GenericRunChildren (GC, IMPORT, EXPORT, CLOCK, RC=STATUS )
    VERIFY_(STATUS)
    call MAPL_TimerOn (MAPL,"TOTAL")

! Prepare exports
!----------------

    if( associated (BLW     ) ) BLW      =  DSFDTS
    if( associated (ALW     ) ) ALW      =  SFCEM - DSFDTS*TRD
    if( associated (RADSRF  ) ) RADSRF   =   (FSW(:,:,  LM  ) + FLW(:,:,  LM))



    if( associated (BLW     ) ) BLW      =  DSFDTS
    if( associated (ALW     ) ) ALW      =  SFCEM - DSFDTS*TRD
    if( associated (RADSRF  ) ) RADSRF   =   (FSW(:,:,  LM  ) + FLW(:,:,  LM))

    ! GEOS-MLT radiation tapering
    if (GEOS_MLT) then

       if( associated (DTDT  ) .or. associated (RADLW ) .or. associated (RADSW )   .or. &
           associated (RADLWMLT) .or. associated (RADSWMLT) .or. &
           associated (RADLWC) .or. associated (RADSWC)   .or. &
           associated (RADSWNA).or. associated (RADSWCNA) .or. &
           associated (RADLWCNA)                             ) then

          allocate(DP(IM,JM,LM), stat=STATUS)
          VERIFY_(STATUS)

          allocate(DMI(IM,JM,LM), stat=STATUS)
          VERIFY_(STATUS)

          DP  = PLE(:,:,1:LM) - PLE(:,:,0:LM-1)
          DMI = MAPL_GRAV / (MAPL_CP * DP)

          ! Keep clear-sky and no-aerosol diagnostics as native GEOS radiation.
          if( associated (RADLWC  ) ) RADLWC   = (FLWCLR(:,:,0:LM-1) - FLWCLR(:,:,1:LM)) * DMI
          if( associated (RADSWC  ) ) RADSWC   = (FSWCLR(:,:,0:LM-1) - FSWCLR(:,:,1:LM)) * DMI
          if( associated (RADSWNA ) ) RADSWNA  = (FSWNA (:,:,0:LM-1) - FSWNA (:,:,1:LM)) * DMI
          if( associated (RADLWCNA) ) RADLWCNA = (FLA   (:,:,0:LM-1) - FLA   (:,:,1:LM)) * DMI
          if( associated (RADSWCNA) ) RADSWCNA = (FSCNA (:,:,0:LM-1) - FSCNA (:,:,1:LM)) * DMI

          ! Blend all-sky SW/LW only.
          if( associated(DTDT) .or. associated(RADSW) .or. associated(RADLW) .or. &
              associated(RADSWMLT) .or. associated(RADLWMLT) ) then

             allocate(PMID_HPA(IM,JM,LM), stat=STATUS)
             VERIFY_(STATUS)

             allocate(WGEOS_SW(IM,JM,LM), stat=STATUS)
             VERIFY_(STATUS)

             allocate(WGEOS_LW(IM,JM,LM), stat=STATUS)
             VERIFY_(STATUS)

             allocate(RADSW_GEOS(IM,JM,LM), stat=STATUS)
             VERIFY_(STATUS)

             allocate(RADLW_GEOS(IM,JM,LM), stat=STATUS)
             VERIFY_(STATUS)

             ! Layer-midpoint pressure in hPa.
             PMID_HPA = 0.5 * (PLE(:,:,0:LM-1) + PLE(:,:,1:LM)) * 0.01

             ! Native GEOS heating rates in K/s.
             RADSW_GEOS = (FSW(:,:,0:LM-1) - FSW(:,:,1:LM)) * DMI
             RADLW_GEOS = (FLW(:,:,0:LM-1) - FLW(:,:,1:LM)) * DMI

             ! Keep RADSW/RADLW as pure native GEOS diagnostics.
             if( associated(RADSW) ) RADSW = RADSW_GEOS
             if( associated(RADLW) ) RADLW = RADLW_GEOS

             ! Only compute blended radiation if it is needed for DTDT or diagnostics.
             if( associated(DTDT) .or. associated(RADSWMLT) .or. associated(RADLWMLT) ) then

                allocate(RADSW_BLEND(IM,JM,LM), stat=STATUS)
                VERIFY_(STATUS)

                allocate(RADLW_BLEND(IM,JM,LM), stat=STATUS)
                VERIFY_(STATUS)

                ! Runtime-controlled tapers for SW and LW radiation.
                !
                ! Pressure decreases upward, so the "upper" pressure bound is
                ! smaller than the "lower" pressure bound.
                !
                ! For each radiation band:
                !   p <= upper hPa : pure ML radiation,        WGEOS = 0
                !   p >= lower hPa : pure native GEOS radiation, WGEOS = 1
                !   otherwise      : smooth log-pressure blend
                !
                ! The smoothstep function is used after mapping log-pressure to
                ! [0, 1]. This gives exact zero/one weights at the requested
                ! pressure bounds while avoiding a sharp discontinuity.

                WGEOS_SW = (log(max(PMID_HPA, tiny(1.0))) - &
                     log(MLRAD_SW_BLEND_UPPER_HPA)) / &
                     (log(MLRAD_SW_BLEND_LOWER_HPA) - &
                     log(MLRAD_SW_BLEND_UPPER_HPA))
                WGEOS_SW = max(0.0, min(1.0, WGEOS_SW))
                WGEOS_SW = WGEOS_SW * WGEOS_SW * (3.0 - 2.0 * WGEOS_SW)

                WGEOS_LW = (log(max(PMID_HPA, tiny(1.0))) - &
                     log(MLRAD_LW_BLEND_UPPER_HPA)) / &
                     (log(MLRAD_LW_BLEND_LOWER_HPA) - &
                     log(MLRAD_LW_BLEND_UPPER_HPA))
                WGEOS_LW = max(0.0, min(1.0, WGEOS_LW))
                WGEOS_LW = WGEOS_LW * WGEOS_LW * (3.0 - 2.0 * WGEOS_LW)

                ! Blended GEOS-MLT SW/LW heating rates.
                ! Avoid 0*NaN at blend endpoints and use ML for invalid
                ! native heating within the transition region.
                ! Scale the signed ML contribution only, including fallbacks.
                ! Keep the raw ML fields unchanged between radiation refreshes.
                RADSW_BLEND = 0.0
                RADLW_BLEND = 0.0

                where (WGEOS_SW <= 0.0)
                   RADSW_BLEND = MLRAD_SW_SCALE * MLRADSW
                elsewhere (WGEOS_SW >= 1.0)
                   RADSW_BLEND = RADSW_GEOS
                elsewhere (ieee_is_finite(RADSW_GEOS))
                   RADSW_BLEND = WGEOS_SW * RADSW_GEOS + &
                                 (1.0 - WGEOS_SW) * (MLRAD_SW_SCALE * MLRADSW)
                elsewhere
                   RADSW_BLEND = MLRAD_SW_SCALE * MLRADSW
                end where

                where (WGEOS_LW <= 0.0)
                   RADLW_BLEND = MLRAD_LW_SCALE * MLRADLW
                elsewhere (WGEOS_LW >= 1.0)
                   RADLW_BLEND = RADLW_GEOS
                elsewhere (ieee_is_finite(RADLW_GEOS))
                   RADLW_BLEND = WGEOS_LW * RADLW_GEOS + &
                                 (1.0 - WGEOS_LW) * (MLRAD_LW_SCALE * MLRADLW)
                elsewhere
                   RADLW_BLEND = MLRAD_LW_SCALE * MLRADLW
                end where

                ! Wherever ML radiation is available, replace a non-finite or
                ! unphysically large native GEOS tendency with the corresponding
                ! finite ML tendency. The regular blending remains unchanged for
                ! physically valid native GEOS tendencies.
                where (PMID_HPA <= MLRAD_P_BOTTOM_HPA .and. &
                       ieee_is_finite(MLRADSW) .and. &
                       (.not. ieee_is_finite(RADSW_GEOS) .or. &
                        abs(RADSW_GEOS) > 1.0))
                   RADSW_BLEND = MLRAD_SW_SCALE * MLRADSW
                end where

                where (PMID_HPA <= MLRAD_P_BOTTOM_HPA .and. &
                       ieee_is_finite(MLRADLW) .and. &
                       (.not. ieee_is_finite(RADLW_GEOS) .or. &
                        abs(RADLW_GEOS) > 1.0))
                   RADLW_BLEND = MLRAD_LW_SCALE * MLRADLW
                end where

                if (.not. all(ieee_is_finite(RADSW_BLEND)) .or. &
                    .not. all(ieee_is_finite(RADLW_BLEND))) then
                   error stop 'GEOS-MLT: nonfinite blended radiation'
                endif

                ! Export blended diagnostics separately.
                if( associated(RADSWMLT) ) RADSWMLT = RADSW_BLEND
                if( associated(RADLWMLT) ) RADLWMLT = RADLW_BLEND
                
                ! DTDT should use the separately blended SW/LW rates.
                ! MLRADJH is independent and added separately.
                if( associated(DTDT) ) then
                   DTDT = (RADSW_BLEND + RADLW_BLEND) * DP
                   DTDT = DTDT + MLRADJH * DP
                end if
    
                deallocate(RADLW_BLEND, stat=STATUS)
                VERIFY_(STATUS)

                deallocate(RADSW_BLEND, stat=STATUS)
                VERIFY_(STATUS)

             end if

             deallocate(RADLW_GEOS, stat=STATUS)
             VERIFY_(STATUS)

             deallocate(RADSW_GEOS, stat=STATUS)
             VERIFY_(STATUS)

             deallocate(WGEOS_SW, stat=STATUS)
             VERIFY_(STATUS)

             deallocate(WGEOS_LW, stat=STATUS)
             VERIFY_(STATUS)

             deallocate(PMID_HPA, stat=STATUS)
             VERIFY_(STATUS)

          end if   ! closes all-sky SW/LW block

          deallocate(DMI, stat=STATUS)
          VERIFY_(STATUS)

          deallocate(DP, stat=STATUS)
          VERIFY_(STATUS)

       end if

    else

       ! Original GEOS radiation path for non-GEOS_MLT runs.
       if( associated (DTDT) ) then
          DTDT = ( (FLW(:,:,0:LM-1) - FLW(:,:,1:LM)) + &
                   (FSW(:,:,0:LM-1) - FSW(:,:,1:LM)) ) * (MAPL_GRAV/MAPL_CP)
       end if

       if( associated (RADLW ) .or. associated (RADSW )   .or. &
           associated (RADLWC) .or. associated (RADSWC)   .or. &
           associated (RADSWNA).or. associated (RADSWCNA) .or. &
           associated (RADLWCNA)                             ) then

          allocate(DMI(IM,JM,LM), stat=STATUS)
          VERIFY_(STATUS)

          DMI = MAPL_GRAV / (MAPL_CP * (PLE(:,:,1:LM) - PLE(:,:,0:LM-1)))

          if( associated (RADLW   ) ) RADLW    = (FLW   (:,:,0:LM-1) - FLW   (:,:,1:LM)) * DMI
          if( associated (RADSW   ) ) RADSW    = (FSW   (:,:,0:LM-1) - FSW   (:,:,1:LM)) * DMI
          if( associated (RADLWC  ) ) RADLWC   = (FLWCLR(:,:,0:LM-1) - FLWCLR(:,:,1:LM)) * DMI
          if( associated (RADSWC  ) ) RADSWC   = (FSWCLR(:,:,0:LM-1) - FSWCLR(:,:,1:LM)) * DMI
          if( associated (RADSWNA ) ) RADSWNA  = (FSWNA (:,:,0:LM-1) - FSWNA (:,:,1:LM)) * DMI
          if( associated (RADLWCNA) ) RADLWCNA = (FLA   (:,:,0:LM-1) - FLA   (:,:,1:LM)) * DMI
          if( associated (RADSWCNA) ) RADSWCNA = (FSCNA (:,:,0:LM-1) - FSCNA (:,:,1:LM)) * DMI

          deallocate(DMI, stat=STATUS)
          VERIFY_(STATUS)

       end if

    end if
    
    call MAPL_TimerOff(MAPL,"TOTAL")

    RETURN_(ESMF_SUCCESS)

  end subroutine RUN

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

end module GEOS_RadiationGridCompMod
