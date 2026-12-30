#!/bin/bash
# Fails if a Windows program imports a function that is not in build/windows-imports.txt (the functions known to exist on
# Windows Vista).  Windows refuses to start a program that imports a function it lacks (STATUS_ENTRYPOINT_NOT_FOUND).
# Usage: check-windows-imports.sh program.exe...    (OBJDUMP: objdump to use, default objdump)
set -e
OBJDUMP=${OBJDUMP:-objdump}
ALLOW="$(dirname "$0")/windows-imports.txt"
bad=0
for exe in "$@"; do
  new=$("$OBJDUMP" -p "$exe" | awk '/DLL Name/{d=$3;next} /^\t[0-9a-f]+ +<none>/{print d, $4}' | sort -u \
        | grep -vxF -f <(grep -v '^#' "$ALLOW"))  || true
  if [ -n "$new" ]; then
    echo "$exe imports functions not in $ALLOW (each must exist on Windows Vista, or the program will not start there):"
    echo "$new" | sed 's/^/  /'
    bad=1
  fi
done
[ $bad = 0 ] && echo "IMPORTS_OK: $*"
exit $bad
