"""
vina_engine.py

Single source of truth for constructing and running AutoDock Vina.

Every Vina invocation in the pipeline MUST go through this module so that the
search ``--seed`` and all sampling parameters (exhaustiveness, num_modes,
energy_range, cpu) are applied consistently.

Historical bug this design prevents
------------------------------------
The production docking path (``batch_docking.py``) previously re-implemented
the Vina command line inline and silently omitted ``--seed`` and every
sampling parameter. That made real screening runs non-reproducible and made
them execute at Vina's built-in defaults instead of the configured protocol.
Centralising command construction here (``build_command``) makes that class of
bug impossible: there is exactly one place that decides the Vina arguments.
"""

from pathlib import Path
import subprocess

from src.docking.base_engine import BaseDockingEngine


class VinaEngine(BaseDockingEngine):
    """AutoDock Vina docking engine.

    Reads all docking parameters from the pipeline configuration once, then
    exposes:

    - :meth:`build_command` - a pure function returning the exact Vina argv
      (no side effects, therefore unit-testable);
    - :meth:`dock` - build the command and run it for a single ligand.
    """

    REQUIRED_BOX_KEYS = (
        "center_x",
        "center_y",
        "center_z",
        "size_x",
        "size_y",
        "size_z",
    )

    def __init__(self, config):
        self.config = config

        self.vina = config["tools"]["vina"]["executable"]

        docking = config["docking"]
        self.cpu = docking["cpu"]
        self.exhaustiveness = docking["exhaustiveness"]
        self.num_modes = docking["num_modes"]
        self.energy_range = docking["energy_range"]
        self.seed = docking["seed"]

    def build_command(
        self, receptor, ligand, docking_box, output_pose,
        exhaustiveness=None, seed=None
    ):
        """Return the full Vina argv for one docking run.

        Pure and deterministic: given the same inputs it always returns the
        same argument list, and it never touches the filesystem. This is the
        method that guarantees ``--seed`` and the configured sampling
        parameters are always present, so it is the natural unit-test target.

        ``exhaustiveness`` may be overridden (e.g. a reduced value for a
        timeout-recovery retry on a slow, highly flexible ligand); when None the
        configured value is used.

        ``seed`` may be overridden to run the SAME ligand under a different RNG
        seed. This is what the replicate-uncertainty stage uses to sample
        Vina's stochastic search distribution (score mean +/- 95% CI and rank
        stability). When None the configured, reproducible seed is used, so
        every existing caller keeps identical, deterministic behaviour.
        """
        missing = [
            key
            for key in self.REQUIRED_BOX_KEYS
            if key not in docking_box
        ]
        if missing:
            raise ValueError(
                "docking_box is missing required keys: "
                f"{missing}. Received keys: {sorted(docking_box)}"
            )

        effective_exhaustiveness = (
            self.exhaustiveness
            if exhaustiveness is None
            else exhaustiveness
        )

        effective_seed = (
            self.seed
            if seed is None
            else seed
        )

        return [
            str(self.vina),
            "--receptor", str(receptor),
            "--ligand", str(ligand),
            "--center_x", str(docking_box["center_x"]),
            "--center_y", str(docking_box["center_y"]),
            "--center_z", str(docking_box["center_z"]),
            "--size_x", str(docking_box["size_x"]),
            "--size_y", str(docking_box["size_y"]),
            "--size_z", str(docking_box["size_z"]),
            "--cpu", str(self.cpu),
            "--seed", str(effective_seed),
            "--exhaustiveness", str(effective_exhaustiveness),
            "--num_modes", str(self.num_modes),
            "--energy_range", str(self.energy_range),
            "--out", str(output_pose),
        ]

    def dock(self, receptor, ligand, docking_box, output_directory):
        """Dock a single ligand and return the pose/log paths.

        Raises ``RuntimeError`` on a non-zero Vina exit code. Callers that need
        to keep going on failure (batch screening) should catch it or use
        :meth:`build_command` directly and manage the subprocess themselves.
        """
        receptor = Path(receptor)
        ligand = Path(ligand)

        output_directory = Path(output_directory)
        output_directory.mkdir(parents=True, exist_ok=True)

        pose_file = output_directory / f"{ligand.stem}_out.pdbqt"
        log_file = output_directory / f"{ligand.stem}.log"

        command = self.build_command(
            receptor=receptor,
            ligand=ligand,
            docking_box=docking_box,
            output_pose=pose_file,
        )

        result = subprocess.run(command, capture_output=True, text=True)

        with open(log_file, "w", encoding="utf-8") as handle:
            handle.write(result.stdout)
            handle.write(result.stderr)

        if result.returncode != 0:
            raise RuntimeError(
                f"Docking failed for {ligand.name}\n\n{result.stderr}"
            )

        return {
            "ligand": ligand.stem,
            "pose": pose_file,
            "log": log_file,
        }
