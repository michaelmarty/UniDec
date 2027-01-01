UniDec: Universal Deconvolution of Mass and Ion Mobility Spectra 
=================================================================

UniDec's Mission: Making it easier to do more with your data.

UniDec is a Bayesian deconvolution program for deconvolution of mass spectra and ion mobility-mass spectra.

It was originally published in: [M. T. Marty, A. J. Baldwin, E. G. Marklund, G. K. A. Hochberg, J. L. P. Benesch, C. V. Robinson, Anal. Chem. 2015, 87, 4370-4376.](http://pubs.acs.org/doi/abs/10.1021/acs.analchem.5b00140)

Detailed descriptions of the algorithm are provided in the paper and subsequent papers. Please cite us if you use UniDec in your research.

Please contact mtmarty@utexas.edu for questions, suggestions, or with any bugs.

## Run files

New analyses keep managed files under a dedicated `<input-stem>_unidecfiles`
folder and use standard names such as `conf.dat`, `input.dat`, `mass.txt`, and
`peaks.dat`. MetaUniDec and UniChrom use an adjacent
`<project-name>_unidecfiles` sidecar so projects in the same directory do
not share external outputs.

Managed paths in `conf.dat` are relative to the config file by default;
explicit absolute paths remain valid overrides. `original_file` records the
source basename. The extracted raw-data checkpoint is `rawdata.npz`, containing
the numeric data, workflow mode, format version, and original filename. It is a
checkpoint of the extracted spectrum, not a copy of the full vendor data.

Existing folders containing basename-prefixed files such as
`sample_conf.dat` remain in legacy naming mode when reopened. UniDec does not
mix or automatically rename the two layouts.

In the conventional MS GUI, **File > Save Figure Presets > Generate PDF Report**
saves the available plots, colored peak table, and analysis parameters in the run
folder. PDF export uses the included Matplotlib backend and requires no separate
installation. See the [PDF report guide](docs/guides/pdf-reports.md).

## Installation

### Binary download 

UniDec may be downloaded from [https://github.com/michaelmarty/UniDec/releases](https://github.com/michaelmarty/UniDec/releases).

This compiled version runs on 64-bit Windows and does not need a conventional installation.
Unzip the folder, put it somewhere convenient, and click `GUI_UniDec.exe` to launch it. If it does not start,
run `installer.bat` as administrator. You only need to do this once.

**If you are seeing issues loading Thermo data or having other bugs,** first delete the folder, then right click on the zip file. Select "Properties" and click "Unblock". Finally, unzip it again and launch it.

### Pip install

UniDec requires Python 3.10 or newer. Create a virtual environment:

    python -m venv venv
	
Activate it with `venv\Scripts\Activate.ps1` in Windows PowerShell, or
`source venv/bin/activate` on Linux/macOS. Then install UniDec with GUI support:

    python -m pip install "UniDec[gui]"

The `gui` extra installs wxPython, which the graphical applications need. For
command-line and Python API use without the GUI, install `UniDec` without the
extra. All dependencies are listed in [pyproject.toml](pyproject.toml).

This also installs command-line launchers. `gunidec` opens the application launcher,
`unidecim` opens the ion mobility application, and `unidec -f <file>` runs
conventional one-dimensional UniDec. You can also open the launcher with:

    python -m unidec.Launcher

Windows ARM64 wheel installation is tested with Python 3.14. On macOS, the wheels
need Apple silicon (ARM64) and macOS 15 or newer, and include everything the
engine needs. Intel Macs are no longer supported.

### Install from source

    git clone https://github.com/michaelmarty/UniDec.git
    bash ./UniDec/build_native.sh          # Linux and macOS only
    python -m pip install "./UniDec[gui]"

The source includes the Windows engine but not a Linux or macOS engine, so build
it before installing. See [Linux install](#linux-install) for what it needs and
[Building the engine](#building-the-engine) for more options.

### Choosing the UniDec mode

Conventional MS and ion mobility-MS are separate applications. Choose **UniDec**
in the launcher for two-column m/z-intensity spectra. Choose **UniDec IM** for
three-column m/z-arrival time-intensity data. A running UniDec window no longer
switches between these modes from the Advanced menu; launch the other application
instead. The standalone ion mobility GUI can also be started with:

    python -m unidec.UniDecIM

or, after installation:

    unidecim

### Linux install

For the GUI on Linux, wxPython must be available in the environment. If pip
cannot find a compatible wxPython wheel, it attempts a source build; see the
[wxPython downloads and installation guidance](https://wxpython.org/pages/downloads/)
for platform-specific options. If you install wxPython through your system
package manager, use a virtual environment with `--system-site-packages` as below.

Install wxPython from the system package manager (`python3-wxgtk4.0` on Debian
and Ubuntu, `python3-wxpython4` on Fedora), then make a virtual environment which
passes this installation through:

```
python -m venv venv --system-site-packages
```

Published wheels include the UniDec engine for x86_64 and ARM64 Linux; ARM64
installation is tested with Python 3.13. The source checkout does not include a
Linux or macOS engine. To run UniDec from a source checkout, or on another
architecture, build the engine from the UniDec source folder before installing
that folder with pip:

    ./build_native.sh

If a package is missing, the script lists what to install with apt, dnf, or
Homebrew. When UniDec is restarted, the engine should now be accessible.

There are a couple of known issues with the GTK UI used under Linux:

- The window does not open with the same proportions as on Windows, but this
can be adjusted once it's open.
- Mouse drags to zoom into plots aren't registered correctly under Wayland.

## Tutorial

You can watch a video tutorial on how to use UniDec here: [https://www.youtube.com/watch?v=e33JxgY6CJY](https://www.youtube.com/watch?v=e33JxgY6CJY).

## Licensing

UniDec is distributed under a completely open source license. Our hope is that this allows UniDec to be
more widely used. If you are interested in including UniDec in another academic or commercial software distribution, 
you are welcome to email mtmarty@utexas.edu for more information. 

UniDec source code and compiled binaries are released under a modified BSD License as described below. Note, we ask
that you cite us in any publications. Quantitative citation metrics will help grant applications to support future development.

By downloading UniDec, you are agreeing to the UniDec and any third party licensing agreements and all terms therein. 

### UniDec License:

Copyright (c) 2016, University of Oxford
              2017-2025, Arizona Board of Regents on behalf of the University of Arizona
              2025-2026, The University of Texas at Austin
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:
1. Redistributions of source code must retain the above copyright
   notice, this list of conditions, and the following disclaimer.
2. Redistributions in binary form must reproduce the above copyright
   notice, this list of conditions, and the following disclaimer in the
   documentation and/or other materials provided with the distribution.
3. Neither the name of the copyright holders nor the
   names of its contributors may be used to endorse or promote products
   derived from this software without specific prior written permission.
4. Any publications that result from use of the software should cite Marty et al. Anal. Chem. 2015. DOI: 10.1021/acs.analchem.5b00140. If UniDec is redistributed or incorporated into other software, it must be clearly indicated to the end user that UniDec is being used, and the request to cite Marty et al. Anal. Chem. 2015. DOI: 10.1021/acs.analchem.5b00140 must be passed on to the end user.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS ''AS IS'' AND ANY
EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDERS OR CONTRIBUTORS BE LIABLE FOR ANY
DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
(INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

### Third Party Licenses

Waters DLLs are distributed under the Waters MassLynxSDK EULA license. The Thermo RawFileReader DLLs are distributed under the RawFileReader.doc license. By downloading and using these DLLs, you are accepting those licenses and these terms. Thermo and Waters are indemnified, defended, and held harmless from any claims, including attorneys’ fees, related to the distribution or use of this software. Redistribution of Waters and Thermo libraries is restricted as described in those licenses. Info on other licenses are provided below.

`THIRD_PARTY_NOTICES.md` lists the compiled libraries in each UniDec package and where to find their licenses.

Intel libraries from the oneAPI are distributed under licenses found in the bin folder. 

UniDec computes Fourier transforms with the Intel libraries on Windows x64 and with [PocketFFT](https://github.com/mreineck/pocketfft) on other systems. PocketFFT is distributed under the BSD 3-Clause license, which is included in unidec/src/pocketfft.

UniDec no longer uses FFTW. The separate IsoDec and IsoGen packages do, and FFTW is distributed under the GPL license.

## UniDec Compatible File Types

UniDec opens text files and several instrument formats. The [importing guide](docs/guides/importing.md) lists them all. Vendor formats can only be read directly on 64-bit x86 Windows.

For MS data, it opens a two-column tab or space delimited list of m/z and intensity values.

UniDec IM opens a three-column tab or space delimited list of m/z, arrival time
(or bin), and intensity values. Sparse matrices are fine for IM-MS.

It is compatible with a text header at the beginning of the file. It will skip lines until it reaches the start of the data.

For Waters .raw files, UniDec is bundled with converters (CDCReader.exe) to 
convert the data to .txt. It will compress the retention time dimension into a single spectrum. 
A single file can be opened directly, or multiple files can be converted using 
Tools > Simple Batch Process Raw To Txt. For a fancier conversion such as extracting specific functions or scans, 
try Tools > Raw to Txt Conversion Wizard. Note: rawreader.exe has been replaced with the MassLynxSDK 4.5 Python library. The Waters converters need MassLynxRaw.dll and/or cdt.dll in the same directory as the converter executables (the unidec/bin folder or the top directory). You can find these at: [https://interface.waters.com/masslynx/developers-area/sdks/](https://interface.waters.com/masslynx/developers-area/sdks/) if they aren't already there. 

Agilent .d files can be read directly if you have the Agilent MassHunter Data Access SDK, which is not included with UniDec. Set the `AGILENT_DA_SDK_DIR` environment variable to the folder with its DLLs. Otherwise, convert the files to mzML.

Thermo .raw files can be opened directly. The Thermo DLLs are included.

Finally, many vendor formats can be converted to mzML using [Proteowizard](http://proteowizard.sourceforge.net/). UniDec opens mzML files directly on Windows, macOS, and Linux.
We use [pymzML](http://pymzml.github.io/intro.html#general-information) for this. Please [cite them](https://www.ncbi.nlm.nih.gov/pubmed/22302572).

UniDec also opens mzXML files using pyteomics (please cite: Goloborodko, A.A.; Levitsky, L.I.; Ivanov, M.V.; and Gorshkov, M.V. (2013) “Pyteomics - a Python Framework for Exploratory Data Analysis and Rapid Software Prototyping in Proteomics”, Journal of The American Society for Mass Spectrometry, 24(2), 301–304. DOI: 10.1007/s13361-012-0516-6 and Levitsky, L.I.; Klein, J.; Ivanov, M.V.; and Gorshkov, M.V. (2018) “Pyteomics 4.0: five years of development of a Python proteomics framework”, Journal of Proteome Research. DOI: 10.1021/acs.jproteome.8b00717).

## MetaUniDec and UniChrom File Types and Importing

With MetaUniDec and UniChrom, everything is stored in a single HDF5 file. 
The HDF5 Import Wizard allows you to import a range of different file types directly into a single HDF5 file for MetaUniDec.
Thermo RAW and mzML files are supported fully, which means that either the scan or time range can be specified.
Text and Waters RAW files are supported for file import. Text files must be a single m/z spectrum.
Waters RAW files will have all scans summed into a single m/z spectrum upon import in MetaUniDec. 
In the Import Wizard window, File > Waters Conversion Wizard allows specific scans to be converted into text files for importing.

In addition to the Import Wizard, the File > Manual File Operations menu allows you to create blank HDF5 
(New File) and load data into it (Add Data Files). Note, Add Data Files will sum all scans together, and Waters data is not supported.
You can select multiple files at once here. 
You can also just copy the data from Xcalibur or MassLynx and then use Add Data From Clipboard. 

The File > Automated Chromatogram Parsing menu parses chromatograms directly into HDF5 files if they have 
predictable scans or times. You can batch process multiple files at once. 

However, if you want to look at chromatography data directly, we now recommend UniChrom. Its top plot can display either the total ion chromatogram (TIC) or base peak chromatogram (BPC), and it allows you to select specific scan ranges either manually or automatically. Use the Chromatogram Type control under Chromatogram Parsing Tools to switch the plot and the chromatogram used for automatic peak detection and parsing; the selection is saved with the HDF5 configuration.

## Building the Engine

The native executable and shared library are deployed to `unidec/bin/`.
The native source and [CMake project](unidec/src/CMakeLists.txt) are in
`unidec/src/`. Building requires CMake 3.25 or later and HDF5 with C and
high-level libraries. Intel MKL is used if CMake finds it. Otherwise, the bundled
PocketFFT is built, which needs a C++ compiler.

From the UniDec repository root, run `bash ./build_native.sh` on Linux or
macOS (Apple silicon; Intel Macs are not tested or supported). For an Intel
oneAPI build on Windows, run `build_native_intel.bat`.
That wrapper uses Ninja and the Visual Studio C++ build tools. For a direct
CMake build, configure with any dependency paths or toolchain options your
environment requires, then build:

```shell
cmake -S unidec/src -B build/native -DCMAKE_BUILD_TYPE=Release
cmake --build build/native --config Release --parallel
```

For the retired Visual Studio solution and project, see the
[archive index](docs/Archives/README.rst). You can also run UniDec using the
[Docker container](https://hub.docker.com/r/michaeltmarty/unidec).

## UniDec Documentation

The documentation is at https://michaelmarty.github.io/UniDec/. Most of it covers using UniDec from Python. Good places to start are:

- [Conventional MS](docs/guides/conventional-ms.md), [ion mobility MS](docs/guides/im-ms.md), and [charge detection MS](docs/guides/cd-ms.md)
- [MetaUniDec](docs/guides/metaunidec.md) and [UniChrom](docs/guides/unichrom.md) for multiple spectra and chromatograms
- [Importing data](docs/guides/importing.md)
- [Python API map](docs/api/index.md)
- [Extending the GUI](docs/guides/gui-extensions.md)

For the graphical applications, see [using the GUI](docs/user/index.md). Those pages came from the wiki and are still being updated.

See the [run debugging guide](docs/architecture/native-boundary.md#debugging-unidec-runs) for failed deconvolutions.

## UniDec Architecture

UniDec is bilingual. The core of the algorithm is written in C and compiled as a binary.
It can be run independently as a command line program fed by a configuration file.

The Python engine and GUI serve as a very extensive wrapper for the C core. 

The conventional engine (`engine.py`) can be operated independently of the GUI.
The IM-MS engine (`modules/IMEng.py`) subclasses it and overrides the operations
that require two-dimensional data while reusing the common deconvolution, peak,
configuration, and reporting workflow.

The GUI is organized with a Model-Presenter-View architecture.
The conventional presenter is `GUniDec.py`, backed by `engine.py` and
`mainwindow.py`. The ion mobility presenter is `UniDecIM.py`, backed by
`modules/IMEng.py` and the IM plot layout in `modules/IM_mainwindow.py`. Each
application fixes its mode at construction, so loading a configuration cannot
silently change the shape of data expected by its engine or view.

MetaUniDec has a similar structure with a presenter (MetaUniDec.py), engine (mudeng.py), and view
 (mudview.py). However, unlike conventional UniDec, MetaUniDec includes a number of additional features to process 
 and analyze data. It relies less heavily on the Python API.

## Getting Started with UniDec in Python

Here is some sample code for how to use the engine. 

    from unidec.engine import UniDec
    
    file_name="test.txt"
    folder="C:\\data"
    
    eng=UniDec()
    
    eng.open_file(file_name, folder)
    
    eng.process_data()
    eng.run_unidec(silent=True)
    eng.pick_peaks()

For an IM-MS script, import the dedicated engine and use the same workflow:

    from unidec.modules.IMEng import UniDecIM

    eng = UniDecIM()
    eng.open_file("imms.txt", "C:\\data")
    eng.process_data()
    eng.run_unidec(silent=True)
    eng.pick_peaks()

Start with `unidec.engine.UniDec` for conventional spectra or
`unidec.modules.IMEng.UniDecIM` for IM-MS data.

You can also run files for simple deconvolution directly from the command line with:

    python -m unidec -f "C:\data\test.txt"

The main GUI class is Launcher. You can launch the Launcher from the command line with:

    python -m unidec.Launcher

Of course, using the pre-compiled version means you don't need to know Python at all and can just click the GUI_UniDec.exe icon to launch the program and get started. However you choose to do it, happy deconvolving!

## Contributing

We welcome contributions from people of all backgrounds. We are generally not interested in contributions from bots. Unfortunately, we have seen a rise in AI-generated code contributions that are not reviewed or tested by the contributor and that contain errors. This creates extra work for the maintainers and can introduce bugs and security vulnerabilities into the codebase.

Before accepting contributions, we ask that you email us at mtmarty@utexas.edu to introduce yourself.
Also, we expect that contributors carefully review any AI-generated code outputs and test the results before submitting.
Contributions that appear to be generated by AI without review and testing may be rejected. Contributions with clear mistakes and errors will be rejected. Contributors should review the CODE_OF_CONDUCT.md file for more information.


## Change Log

See [CHANGELOG.md](CHANGELOG.md) for what changed in each version.

## Additional License Info

h5py: http://docs.h5py.org/en/stable/licenses.html

wxpython: https://wxpython.org/pages/license/index.html

numpy: https://www.numpy.org/license.html

scipy: https://www.scipy.org/scipylib/license.html

matplotlib: https://matplotlib.org/users/license.html

natsort: https://github.com/SethMMorton/natsort/blob/master/LICENSE

pymzml: https://github.com/pymzml/pymzML/blob/master/LICENSE.txt

networkx: https://networkx.github.io/documentation/networkx-1.10/reference/legal.html

License-Zoombox and Zoomspan:

Copyright (c) 2010, Duke University and the United States Department of
Veterans Affairs. All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:
   * Redistributions of source code must retain the above copyright notice,
     this list of conditions and the following disclaimer.
   * Redistributions in binary form must reproduce the above copyright
     notice, this list of conditions and the following disclaimer in the
     documentation and/or other materials provided with the distribution.
   * Neither the name of Duke University nor the United States Department
     of Veterans Affairs may be used to endorse or promote products derived
     from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS ''AS
IS'' AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO,
THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDERS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY
OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH
DAMAGE.

For portions of this code, copyright and license information differs from
the above. In these cases, copyright and/or license information is inline.



