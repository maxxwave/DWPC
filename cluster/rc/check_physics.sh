#!/bin/bash
# Stops if physics.sh still holds the anti-notch pinning instead of the JMMM double-notch values.
HERE=$(cd $(dirname $0) && pwd)
source $HERE/physics.sh
echo "pinning: $PINNING_SOURCE   A2=$A2  A4=$A4   wire ${L} x ${LY} x ${LZ} m"
if [ "$PINNING_SOURCE" != "JMMM2026" ]; then
  echo "STOP: set A2, A4, L, LY, LZ in cluster/rc/physics.sh to the values of the JMMM paper"
  echo "      and PINNING_SOURCE=JMMM2026, then run this script again."
  exit 1
fi
