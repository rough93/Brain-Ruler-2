"""Small deterministic synthetic NIfTI volumes for the viewer and CLI examples."""
import nibabel as nib
import numpy as np


NAMES = ("Nested Boxes", "Head Phantom", "Rotated Slabs")
HEAD_POINTS = ((.5, 4, 4), (45.5, 30, 28), (2.5, 5, 4))
BOX_AFFINE = np.array([[0, -3, 0, 10], [2, 0, 0, 20], [0, 0, -4, 30], [0, 0, 0, 1.0]])


def write_example(directory, name):
    if name == "Nested Boxes":
        i, j, k = np.indices((9, 9, 9))
        margin = np.maximum.reduce([abs(i-4), abs(j-4), abs(k-4)])
        head, brain = margin <= 3, margin <= 1
        intensity = 12*i + 7*j + 4*k + 50*brain
        affine = BOX_AFFINE
    elif name == "Head Phantom":
        i, j, k = np.indices((51, 65, 59))
        x, y, z = i-25, j-30, k-28
        outer = (x/20)**2 + (y/25)**2 + (z/24)**2
        inner = (x/16)**2 + (y/20)**2 + (z/19)**2
        nose = (x/4)**2 + ((y-24)/6)**2 + ((z+1)/5)**2 <= 1
        head, brain = (outer <= 1) | nose, inner <= 1
        intensity = head*(65 + 32*(outer > .85)) + brain*(60 + 24*np.cos(x/3)*np.cos(y/4))
        affine = np.eye(4)
    elif name == "Rotated Slabs":
        head = np.zeros((15, 11, 9), bool)
        brain = head.copy()
        head[3:12, 1:10, 1:8] = True
        brain[5:10, 3:8, 3:6] = True
        intensity = 60*head + 80*brain
        affine = np.array([[0, -4, 0, 10], [3, 0, 0, 20], [0, 0, 5, -30], [0, 0, 0, 1.]])
    else:
        raise ValueError("Unknown synthetic example")
    directory.mkdir()
    paths = []
    for label, data in (("head", head.astype("uint8")), ("brain", brain.astype("uint8")),
                        ("structural", intensity.astype("int16"))):
        image = nib.Nifti1Image(data, affine)
        image.header.set_xyzt_units("mm")
        path = directory / (label + ".nii.gz")
        nib.save(image, path)
        paths.append(path)
    return tuple(paths)
