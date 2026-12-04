# Measurement examples

| Case | Input and intended use | Reference or status |
| --- | --- | --- |
| Parallel triangles | Copy the synthetic JSON in the [measurement guide](../measurement/README.md) and run its CLI command. | Exact separation 6 mm. |
| Nested boxes | Generate the two synthetic NIfTI files and run the commands below. Rotated, reflected, anisotropic grid. | Exact separation 4 mm in both directions. |
| McGill ICBM152 nonlinear symmetric 6th generation | Choose the NIfTI archive from the [McGill atlas page](https://www.mcgill.ca/bic/software/tools-data-analysis/anatomical-mri/atlases/icbm152-non-linear). Use its head and brain masks as a candidate aligned pair. | Average of 152 scans. Import smoke candidate only. The brain mask represents a whole-brain boundary and supplies no cortical ground truth. Archive access returned HTTP 403 during this milestone. |
| OpenNeuro ds008765 v1.2.1 | [Pinned release](https://openneuro.org/datasets/ds008765/versions/1.2.1), [dataset metadata](https://github.com/OpenNeuroDatasets/ds008765/blob/1.2.1/dataset_description.json). | CC0 individual MRI candidate for later import after preparing aligned masks. The structural scans were defaced using pydeface. Frontal scalp and landmarks are unsuitable for full-head or EEG validation. Metadata inspected only. |

Run from the repo root using a fresh output directory.

```sh
python examples/nested_boxes.py boxes
python measurement/nifti_measure.py --head boxes/head.nii.gz --brain boxes/brain.nii.gz --from head --point 0.5 4 4
python measurement/nifti_measure.py --head boxes/head.nii.gz --brain boxes/brain.nii.gz --from brain --point 2.5 4 4
```

Expected world endpoints are (-2, 25, 14) mm and (-2, 21, 14) mm respectively.

Atlas copyright (C) 1993–2009 Louis Collins, McConnell Brain Imaging Centre,
Montreal Neurological Institute, McGill University. Retain the copyright notice
in all copies and consult the terms on the linked atlas page.
