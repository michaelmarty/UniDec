# Third-party notices

UniDec packages include the compiled libraries below. Each keeps its own license.
The license texts are in `third-party-licenses/` unless another location is given.

| Library | Included in | License |
| --- | --- | --- |
| HDF5 | All packages | [BSD 3-Clause](third-party-licenses/HDF5.txt) |
| zlib | Windows and Linux | [zlib](third-party-licenses/zlib.txt) |
| libaec, including its `szip` library | pip packages | [BSD 2-Clause](third-party-licenses/libaec.txt) |
| PocketFFT | All packages except Windows x64 | BSD 3-Clause, `unidec/src/pocketfft/LICENSE.md` |
| Intel oneMKL | Windows x64 | Intel Simplified Software License, see below |
| Intel compiler and OpenMP libraries: `libiomp5md.dll`, `libmmd.dll`, `svml_dispmd.dll` | Windows x64 | Intel End User License Agreement for Developer Tools, see below |
| LLVM OpenMP (`libomp`) | macOS | [Apache 2.0 with LLVM Exceptions](third-party-licenses/LLVM-OpenMP.txt) |
| GCC OpenMP (`libgomp`) | Linux | [GPL 3.0](third-party-licenses/GPL-3.0.txt) with the [GCC Runtime Library Exception](third-party-licenses/GCC-Runtime-Library-Exception.txt) |
| Waters MassLynx SDK: `MassLynxRaw.dll`, `cdt.dll` | Windows | `unidec/bin/Waters_MassLynxSDK_EULA.txt` |
| Microsoft Visual C++ and Universal C runtimes | Windows | Microsoft Software License Terms |

**Intel:** both licenses are in `unidec/bin/intel-software-development-tools-license-overview-august-2024.pdf`.
They do not allow reverse engineering, decompiling, or disassembling the Intel
libraries.

**GCC:** the Linux packages contain an unmodified `libgomp` from AlmaLinux 8, apart
from its library search path. Its source is available from
<https://gcc.gnu.org/> and as the `gcc-8.5.0` source package at
<https://repo.almalinux.org/vault/8/BaseOS/Source/Packages/>.

The Windows application also includes Python and other Python packages. Their licenses
are in `third-party-licenses/python-packages/` in the application folder. The
licenses for the OpenSSL, Tcl/Tk, and LibTomMath libraries that come with Python are
in `third-party-licenses/windows-app/`.
