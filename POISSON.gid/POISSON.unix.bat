#!/bin/sh
# OutputFile: "$1.txt"               # GiD mostrará este log

# --- argumentos que GiD pasa -------
PROJECT="$1"        # p.ej. intento_2
PRJDIR="$2"         # p.ej. /Users/.../intento_2.gid
PTYPEDIR="$3"       # p.ej. /Applications/.../calor.gid
# -----------------------------------

SOLVER="$PTYPEDIR/exec/main_exec"        # SIN .exe en macOS

# (descomenta estas líneas si quieres ver qué valores llegan)
echo "PROJECT=$PROJECT"
echo "PRJDIR=$PRJDIR"
echo "PTYPEDIR=$PTYPEDIR"
echo "SOLVER=$SOLVER"

# limpiar resultados anteriores
rm -f "$PRJDIR/$PROJECT.post.res"
rm -f "$PRJDIR/$PROJECT.results"

# lanzar el solver y volcar stdout+stderr al log
"$SOLVER" "$PRJDIR/$PROJECT.dat" "$PRJDIR/$PROJECT" 

# renombrar el archivo generado por el solver
mv "$PROJECT.results" "$PROJECT.post.res"