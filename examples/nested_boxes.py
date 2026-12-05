"""Write the synthetic nested-box example into a new directory."""
import sys
from pathlib import Path

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from measurement.volume_examples import write_example


def write_boxes(directory):
    write_example(directory, "Nested Boxes")


if __name__ == "__main__":
    write_boxes(Path(sys.argv[1]))
