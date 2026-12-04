# Windows x64 research proof of concept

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

Only Windows x64 is built. Later macOS and Linux trials can reuse the launcher
and folder build on native runners and verify the same self-check on a display.
