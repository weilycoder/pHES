"""Format, regenerate, and test the SHA-256 digests for example outputs."""

import hashlib
import json
from collections.abc import Mapping
from pathlib import Path

from pHES.parser import EquilibriumInput
from pHES.solver import EquilibriumSolver, EquilibriumState
from tests.fixtures import EXAMPLES_DIRECTORY

OUTPUT_HASHES_PATH = EXAMPLES_DIRECTORY / "output_hashes.json"


def example_input_paths() -> tuple[Path, ...]:
    """Return every example input in a stable order."""
    return tuple(sorted(EXAMPLES_DIRECTORY.glob("*.json5")))


def serialize_example_output(states: Mapping[float, EquilibriumState]) -> bytes:
    """Return canonical, compact UTF-8 JSON bytes for solve() results."""
    output = {
        "states": [
            {
                "value": states[value].value,
                "variable": states[value].variable,
                "adjuster": states[value].adjuster,
                "dose": states[value].dose,
                "concentrations": states[value].concentrations,
                "phases": {
                    name: {
                        "status": phase.status,
                        "amount": phase.amount,
                        "saturation_index": phase.saturation_index,
                    }
                    for name, phase in states[value].phases.items()
                },
            }
            for value in sorted(states)
        ]
    }
    return json.dumps(
        output, ensure_ascii=False, separators=(",", ":"), allow_nan=False
    ).encode("utf-8")


def example_output_sha256(states: Mapping[float, EquilibriumState]) -> str:
    """Return the SHA-256 hex digest of an example's canonical output data."""
    return hashlib.sha256(serialize_example_output(states)).hexdigest()


def compute_example_output_hashes() -> dict[str, str]:
    """Compute the saved digest for every current example input."""
    hashes: dict[str, str] = {}
    for input_path in example_input_paths():
        states = EquilibriumSolver(EquilibriumInput(input_path)).solve()
        hashes[input_path.name] = example_output_sha256(states)
    return hashes


def format_example_output_hashes(hashes: Mapping[str, str]) -> bytes:
    """Return human-readable UTF-8 JSON bytes for the digest file."""
    text = json.dumps(hashes, ensure_ascii=False, indent=2, sort_keys=True) + "\n"
    return text.encode("utf-8")


def read_example_output_hashes() -> dict[str, str]:
    """Read and validate the saved example-output digest mapping."""
    data = json.loads(OUTPUT_HASHES_PATH.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise TypeError("Example output hash file must contain a JSON object")
    hashes: dict[str, str] = {}
    for name, digest in data.items():
        if not isinstance(name, str) or not isinstance(digest, str):
            raise TypeError("Example output hashes must map names to strings")
        hashes[name] = digest
    return hashes


def write_example_output_hashes() -> Path:
    """Regenerate the digest file from the current example inputs and solver."""
    OUTPUT_HASHES_PATH.write_bytes(
        format_example_output_hashes(compute_example_output_hashes())
    )
    return OUTPUT_HASHES_PATH


def main() -> None:
    path = write_example_output_hashes()
    print(path.relative_to(EXAMPLES_DIRECTORY.parent))


if __name__ == "__main__":
    main()
