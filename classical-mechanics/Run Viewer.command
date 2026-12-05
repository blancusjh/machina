#!/bin/zsh
set -e
# Launch the Antikythera example built by the desktop preset.
cd "${0:A:h}"
exec ./machina view "$@"
