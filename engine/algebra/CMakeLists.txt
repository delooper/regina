# algebra

# Files to compile
SET ( FILES
  abeliangroup.cpp
  bilinearform.cpp
  cellulardata.cpp
  cellulardata.components.cpp
  cellulardata.pi1.cpp
  cellulardata.cup.cpp
  cellulardata.init.bdry.cpp
  cellulardata.init.cover.cpp
  cellulardata.spin.cpp
  cellulardata.alexmv.cpp
  cellulardata.init.cc.cpp
  cellulardata.init.hom.cpp
  cellulardata.init.indexing.cpp
  cellulardata.init.pi1.cpp
  cellulardata.locators.cpp
  cellulardata.lookups.cpp
  cellulardata.output.cpp
  cellulardata.simpaut.cpp
  cellulardata.tests.cpp
  covers.cpp
  grouppresentation.cpp
  intersectionform.cpp
  homgrouppresentation.cpp
  markedabeliangroup.cpp
  laurentideal.cpp
  laurentmv.cpp
  groebner.cpp
  torsionlinkingform.cpp
  )

# Prepend folder name
FOREACH ( SOURCE_FILE ${FILES} )
  SET ( SOURCES ${SOURCES} algebra/${SOURCE_FILE})
ENDFOREACH(SOURCE_FILE)
SET(SOURCES ${SOURCES} PARENT_SCOPE)

if (${REGINA_INSTALL_DEV})
  INSTALL(FILES
    abeliangroup.h
    bilinearform.h
    cellulardata.h
    cellulardata.simpaut.h
    laurentmv.h
    groebner.h
    grouppresentation.h
    intersectionform.h
    homgrouppresentation.h
    markedabeliangroup.h
    laurentideal.h
    torsionlinkingform.h
    DESTINATION "${PKGINCLUDEDIR}/algebra" COMPONENT Development)
endif (${REGINA_INSTALL_DEV})
