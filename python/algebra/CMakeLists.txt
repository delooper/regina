# algebra

# Files to compile
SET ( FILES
  abeliangroup.cpp
  cellulardata.cpp
  grouppresentation.cpp
  homgrouppresentation.cpp
  intersectionform.cpp
  laurentmv.cpp
  markedabeliangroup.cpp
  pyalgebra.cpp
  torsionlinkingform.cpp
  )

# Prepend folder name
FOREACH ( SOURCE_FILE ${FILES} )
  SET ( SOURCES ${SOURCES} algebra/${SOURCE_FILE})
ENDFOREACH(SOURCE_FILE)
SET(SOURCES ${SOURCES} PARENT_SCOPE)

