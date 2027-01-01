# -*- mode: python -*-
import datetime
import hashlib
from importlib import metadata
import os
from pathlib import Path
import platform
import re
import shutil
import sys

from PyInstaller.utils.hooks import collect_data_files, collect_dynamic_libs, get_package_paths


root = Path(SPECPATH)
# Match IsoDecGUI's preference for the development checkout.
isodec_checkout = root.parent / "IsoDec"
package_paths = [str(root)]
# PyInstaller's module graph does not resolve PEP 660 editable installs, so add an
# editable importer's source root. PyInstaller already searches site-packages, and
# PyInstaller 7 rejects it as an extra path.
importer_base, _ = get_package_paths("UniDecImporter")
if Path(importer_base).name != "site-packages":
    package_paths.insert(0, importer_base)
pymzml_dir = Path(get_package_paths("pymzml")[1])
if (isodec_checkout / "isodec" / "__init__.py").is_file():
    package_paths.insert(0, str(isodec_checkout))
isogen_checkout = isodec_checkout / "extern" / "IsoGen"
if (isogen_checkout / "isogen" / "__init__.py").is_file():
    package_paths.insert(0, str(isogen_checkout))
sys.path[:0] = package_paths

system = platform.system()
outputdir = "UniDec_" + system

# Preserve package-relative paths used by the native loaders and importers.
datas = []
binaries = []
for package in ("UniDecImporter", "isodec", "isogen", "pymzml"):
    datas += collect_data_files(package, excludes=["src/**", "tests/**", "**/*.lib"])
    binaries += collect_dynamic_libs(package)

bin_dir = root / "unidec" / "bin"
for name in ("cacert.pem", "logo.ico", "mass_table.csv", "UniDecLogoMR.png",
             "unimod.sqlite", "Waters_MassLynxSDK_EULA.txt",
             "intel-software-development-tools-license-overview-august-2024.pdf"):
    datas.append((str(bin_dir / name), "unidec/bin"))
for name in ("Presets", "Example Data"):
    datas.append((str(bin_dir / name), "unidec/bin/" + name))
datas.append((str(root / "unidec" / "metaunidec" / "images"), "unidec/metaunidec/images"))
datas.append((str(root / "unidec" / "src" / "pocketfft" / "LICENSE.md"), "unidec/src/pocketfft"))
# IsoGen loads this database lazily for ProForma modification and fragment matching.
datas.append((
    str(isodec_checkout / "extern" / "IsoGen" / "isogen" / "resources" / "protein_modifications.json.gz"),
    "isogen/resources",
))

if system == "Windows":
    for name in ("UniDec.exe", "CDCReader.exe", "unideclib.dll"):
        binaries.append((str(bin_dir / name), "unidec/bin"))
    binaries += [
        (str(path), "unidec/bin")
        for path in bin_dir.glob("*.dll")
        if path.name != "unideclib.dll"
    ]
else:
    native_name = "unidecmac" if system == "Darwin" else "unideclinux"
    binaries.append((str(bin_dir / native_name), "unidec/bin"))
    library_name = "libunideclib.dylib" if system == "Darwin" else "libunideclib.so"
    binaries.append((str(bin_dir / library_name), "unidec/bin"))

hiddenimports = [
    "scipy.special._ufuncs_cxx", "scipy.linalg.cython_blas", "scipy.linalg.cython_lapack",
    "scipy.special.cython_special", "matplotlib.backends.backend_ps",
    "matplotlib.backends.backend_pdf", "pycparser",
]
excluded_optional_visualization_packages = [
    # These optional visualization packages are not used by the desktop application.
    "altair", "marimo", "mpld3", "polars",
]
if system == "Windows":
    hiddenimports += ["clr", "clr_loader", "pythonnet"]

a = Analysis(
    [str(root / "unidec" / "Launcher.py")],
    pathex=package_paths,
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    excludes=["IPython", "statsmodels", "pyopenms", "sklearn", "torch",
              "PyQt5", "PySide2", "shiboken2",
              *excluded_optional_visualization_packages],
)
pyz = PYZ(a.pure)
exe = EXE(
    pyz, a.scripts, [], exclude_binaries=True, name="GUI_UniDec",
    debug=False, strip=False, upx=False, console=True,
    icon=str(bin_dir / "logo.ico"),
)
coll = COLLECT(exe, a.binaries, a.datas, strip=False, upx=False, name=outputdir)

# Respect --distpath and package without launching an interactive GUI during builds.
destination = Path(DISTPATH) / outputdir
# Frozen pymzML looks beside the executable instead of inside its package.
shutil.copytree(pymzml_dir / "obo", destination / "obo", dirs_exist_ok=True)
for name in ("readme.md", "CHANGELOG.md", "LICENSE", "THIRD_PARTY_NOTICES.md", "installer.bat"):
    shutil.copy2(root / name, destination / name)
shutil.copytree(root / "third-party-licenses", destination / "third-party-licenses", dirs_exist_ok=True)

# Copy the license files of Python and of every bundled package.
python_licenses = destination / "third-party-licenses" / "python-packages"
distributions = metadata.packages_distributions()
bundled = {re.split(r"[./\\]", entry[0])[0] for entry in [*a.pure, *a.binaries]}
for name in sorted({name for package in bundled for name in distributions.get(package, ())} - {"UniDec"}):
    distribution = metadata.distribution(name)
    copied = 0
    for file in distribution.files or ():
        parts = list(file.parts)
        if ".." in parts or file.suffix in (".py", ".pyc", ".pyi", ".h"):
            continue
        in_metadata = parts[0].endswith(".dist-info")
        if not (in_metadata and "licenses" in parts[1:-1]
                or re.search(r"licen[sc]e|copying|copyright|notice", file.name, re.IGNORECASE)):
            continue
        if in_metadata:
            parts = parts[2:] if parts[1] == "licenses" else parts[1:]
        target = python_licenses.joinpath(f"{name}-{distribution.version}", *parts)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(distribution.locate_file(file), target)
        copied += 1
    if not copied:
        print(f"WARNING: no license file found for {name} {distribution.version}")
python_license = Path(sys.base_prefix) / "LICENSE.txt"
if python_license.is_file():
    shutil.copy2(python_license, python_licenses / "Python-LICENSE.txt")
else:
    print("WARNING: no license file found for Python")

if os.environ.get("UNIDEC_ZIP_BUILD", "").lower() in ("1", "true", "yes"):
    archive = shutil.make_archive(
        str(Path(DISTPATH) / (outputdir + "_" + datetime.date.today().strftime("%y%m%d"))),
        "zip", root_dir=DISTPATH, base_dir=outputdir,
    )
    with open(archive, "rb") as stream:
        digest = hashlib.sha256()
        for block in iter(lambda: stream.read(65536), b""):
            digest.update(block)
    print("ZIP:", archive)
    print("SHA256:", digest.hexdigest())
else:
    print("Skipping archive; set UNIDEC_ZIP_BUILD=1 to create it.")
