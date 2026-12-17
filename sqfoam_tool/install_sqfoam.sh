#!/bin/bash
# sqfoam installer — puts a `sqfoam` command on the PATH.
# The command runs the code in this repository directly (no copy), so a
# `git pull` updates it; rerun this script only if you move the repository.
# Assumes OpenFOAM-6 + LIGGGHTS + CFDEMcoupling + libsqCfdem are already built
# (see docs/INSTALL.md in the repository root to build the stack itself).
set -e
SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/sqfoam"
BIN="$HOME/.local/bin"; mkdir -p "$BIN"
cat > "$BIN/sqfoam" << SH
#!/bin/bash
exec python3 "$SRC/__main__.py" "\$@"
SH
chmod +x "$BIN/sqfoam"
echo "installed sqfoam -> $BIN/sqfoam (runs $SRC)"
if [ -d "$HOME/.local/sqfoam" ]; then
  echo "NOTE: an older copied install is in ~/.local/sqfoam; it is no longer used and can be deleted."
fi
case ":$PATH:" in *":$BIN:"*) : ;; *)
  echo "NOTE: add ~/.local/bin to PATH:  echo 'export PATH=\$HOME/.local/bin:\$PATH' >> ~/.bashrc" ;;
esac
echo "next:  sqfoam doctor"
