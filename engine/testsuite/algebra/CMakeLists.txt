# Files to compile
SET ( FILES
  abeliangroup.cpp
  bilinearform.cpp
  torsionlinkingform.cpp
  cellulardata.cpp
  cellulardatapi1.cpp
  covers.cpp
  groebner.cpp
  grouppresentation.cpp
  markedabeliangroup.cpp
  mpolyz.cpp
  )

# Prepend folder name
FOREACH ( SOURCE_FILE ${FILES} )
  SET ( SOURCES ${SOURCES} algebra/${SOURCE_FILE})
ENDFOREACH(SOURCE_FILE)
SET(SOURCES ${SOURCES} PARENT_SCOPE)

