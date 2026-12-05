# Native research preview bundles

Download the Brain-Ruler-windows-x64 artifact from the PR smoke run and extract
the entire ZIP into a folder. Keep Brain-Ruler.exe beside its _internal folder.
Double-click the executable to view generated nested boxes. The folder includes
the Python runtime, scientific libraries and Tk. A separate Python installation
is unnecessary. The console is intentional so startup errors remain visible.

In PowerShell, run `.\Brain-Ruler.exe --self-check` to generate temporary masks,
measure their 4 mm separation, open and draw the Tk window, then exit. To load
aligned files use the same arguments as brain-ruler-viewer, starting with
`.\Brain-Ruler.exe --head ... --brain ...`. The executable is unsigned and
Windows may display a publisher warning.

The two Unix artifacts contain tar.gz archives that preserve executable modes and
symbolic links. Unzip the Actions download, unpack the inner archive with
`tar -xzf <archive>`, and run `./Brain-Ruler/Brain-Ruler --self-check` from
the extraction directory. Omit the flag to keep the synthetic demo open.

The macOS job targets Apple Silicon (arm64) using the macos-15 runner. The
console executable has no Developer ID signature or notarization. The Linux
job targets x86_64 on Ubuntu 22.04 with glibc 2.35 and uses Xvfb for its Tk
check. Other distributions, older glibc versions, Intel Macs, and interactive
launch on unmanaged desktops require separate validation.

In the viewer, choose **Open masks…**, then select the head and brain NIfTI files
in that order. To load an aligned intensity background too, tick **Include
structural image** before opening. The file list identifies the active session.
A successful load clears the previous point and measurement. Cancel any picker
to keep the active session.

This preview measures supplied aligned head and brain masks. The brain endpoint
is a segmentation boundary; anatomical validation is pending access to a suitable
reference dataset. The four-origin route is a synthetic geometry prototype only.
EEG mapping is outside this preview. The original MATLAB files are retained.

The bundled self-check opens generated files, picks a source point in the mapped
Tk window and reads the exported 4 mm CSV back. It supplies the file dialog
responses automatically. Interactive native-dialog checks remain a manual step.
