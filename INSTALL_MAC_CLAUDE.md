# Installing Overture and CG on a Mac with Claude Code

This file is meant for an AI coding assistant such as Claude Code. To use it, start Claude Code on the
target Mac and say:

> Please install Overture and CG on this Mac by following `INSTALL_MAC_CLAUDE.md` in
> https://github.com/wdhenshaw/overtureFramework (clone the repo into `~/overtureFramework` first).

---

## Instructions for Claude

Install Overture, its supporting packages (HDF5, A++P++, LAPACK, optionally PETSc) and CG (the
PDE solvers), with working X11/Motif/OpenGL graphics, on this Apple Silicon Mac.

**`INSTALL_MAC` in this repo is the authoritative procedure.** Follow it step by step and in order.
This file only adds what an assistant needs to know to carry it out. If this file and
`INSTALL_MAC` ever disagree, follow `INSTALL_MAC` and mention the disagreement in your final report.

### 1. Check the machine first

Before installing anything, check and report:

- `uname -m` prints `arm64`. If it prints `x86_64` you are running under Rosetta: stop and ask.
- `sw_vers -productVersion` and `clang --version`. `INSTALL_MAC` was last tested on macOS 14.7
  with Apple clang 15. A newer version is fine, but keep it in mind (see section 4).
- What is already installed: Xcode command line tools (`xcode-select -p`), Homebrew
  (`brew --prefix` should print `/opt/homebrew`), gfortran (`gfortran --version`), XQuartz
  (`/Applications/Utilities/XQuartz.app`), and the Homebrew packages `openmotif`, `mesa`,
  `mesa-glu`, `perl`. Skip any step whose result is already in place.
- If `brew --prefix` prints `/usr/local`, that is an Intel Homebrew whose libraries are the wrong
  architecture. Stop and ask the user. Do not install a second Homebrew yourself.

### 2. Steps the user must do

Some Stage I steps need a GUI, a password or `sudo`. Ask the user to do these, and wait until
they say they're done:

- Installing Xcode from the App Store, and the dialog opened by `xcode-select --install`.
- The Homebrew installer, which asks for a password. The user can type `! <command>` in Claude
  Code to run it.
- The gfortran and XQuartz `.pkg` installers.

### 3. Doing the build from Claude Code

- **Shell:** `INSTALL_MAC` is written for tcsh (`setenv`). Your shell tool is probably bash or
  zsh, and its environment does not carry over from one command to the next. Write the Stage III
  variables as `export` lines to `~/overture-env.sh` and start each build command with
  `source ~/overture-env.sh &&`. Also put `.` at the front of `PATH` in that file
  (`export PATH=.:/opt/homebrew/bin:$PATH`): many Overture and CG scripts assume `.` is in the
  path (see `README`). Don't change the user's `.cshrc` or `.zshrc` unless they ask;
  at the end, offer the `setenv` lines from `INSTALL_MAC` for them to add.
- **Long steps:** `brew install openmotif` (with its dependencies), `brew install mesa`, the
  Overture `make` and the CG `make` can each take a long time. Run them in the background, save
  the output to a log file, and check the log for errors rather than trusting the exit status.
- **`buildOverture` asks for confirmation** if `$OvertureBuild` already exists. Make sure you
  are not about to overwrite a build the user wants to keep before answering `y`.
- **Where `cgad` ends up:** CG puts executables in `cg/<solver>/bin/`, or in
  `$CGBUILDPREFIX/<solver>/bin/` if `CGBUILDPREFIX` is set.

### 4. Problems you may hit, and what to do

`INSTALL_MAC` is known to work as written on the tested setup. Newer versions of Xcode, macOS or
gfortran may still cause new problems. In that case:

- **Diagnose before patching.** Find the actual error in the log. Don't work around it by
  changing which libraries are linked.
- **Keep fixes small and in the source tree** (`~/overtureFramework`), not just in the build copy
  in `$Overture`, because `buildOverture` copies the source over the build. After changing
  anything under `Overture/Overture/config`, rerun `./buildOverture` and `./configure`.
- **List every change you make** (file, change, reason) in your final report, so the maintainer
  can decide whether it belongs in the repo.

Problems that may come up:

- **"call to undeclared function" / implicit-function-declaration errors in C files.** Newer Apple
  clang treats these as errors. Prefer adding the missing `#include` or declaration. If there are
  many, adding `-Wno-error=implicit-function-declaration` to `cc_FLAGS` in
  `Overture/Overture/config/MakeDefs.darwin` is acceptable. Report which you did.
- **Fortran argument-mismatch errors.** `-fallow-argument-mismatch` is already in
  `MakeDefs.darwin` and `cg/config/make.Darwin`. Check that it reached the compile line.
- **`configure` says an environmental variable DOES NOT EXIST.** One of the Stage III variables
  is unset or wrong, often `HDF` or `LAPACK`. Check `~/overture-env.sh`.

### 5. Things not to do

An earlier attempt at this install mixed XQuartz's OpenGL (`/opt/X11/lib/libGL`) with Homebrew's
Motif and X libraries. That put two different `libX11`s in one process, and it then needed a
series of fragile workarounds to get graphics working. `INSTALL_MAC` avoids all of that by taking
X11, Motif and OpenGL (Mesa) from Homebrew only. So:

- Don't point `XLIBS`, `MOTIF` or `OpenGL` at `/opt/X11`. XQuartz is only the X server.
- Don't force-load static libraries (`-Wl,-force_load,...libXm.a`, `libXt.a`, `libXmu.a`) and
  don't change the link order of the X libraries.
- Don't run `install_name_tool` on `libOverture.dylib` or `libOgmg.dylib`. The build already
  gives them absolute install names.
- Don't change XQuartz settings such as `enable_iglx`.

If graphics still don't work, stop and report what you see rather than trying these.

### 6. Check that it worked

Don't rely on exit codes: these programs can exit 0 without having drawn anything.

1. **Overture:** in `$Overture`, `make check` should pass except for one grid generation check,
   which is expected to fail. Report the summary.
2. **Graphics:** with XQuartz running, open a sample grid in plotStuff:
   ```
   cd $Overture/sampleGrids && $Overture/bin/plotStuff cic.hdf
   ```
   (if `cic.hdf` isn't there, use any `.hdf` file in that folder). A window should open showing
   the grid lines. Ask the user to confirm, or take a screenshot if you have a screenshot tool.
   Then try `$Overture/bin/ogen` to check that the menus appear.
3. **CG:** in `~/overtureFramework/cg`, run `make check-quiet` and report the results. At
   minimum, `cgad` must build and its checks must run without crashing.

### 7. Final report

When you're done, tell the user:

- which steps you did and which were already in place;
- the versions of macOS, clang, gfortran and the Homebrew packages;
- the `make check` and `make check-quiet` results, and whether the graphics check succeeded;
- every change you made to files in the repo, with the reason (see section 4);
- anything in `INSTALL_MAC` that was wrong, unclear or out of date.
