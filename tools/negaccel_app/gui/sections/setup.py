"""Run-setup form section for the NegAccel GUI."""

from __future__ import annotations

from negaccel_app.workflow.domains.setup import multigrid_level_support

from ..common import (
    QCheckBox,
    QComboBox,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QSpinBox,
    QVBoxLayout,
    QWidget,
    nested_get,
    set_combo_value,
)


def _solver_settings_group(title: str, rows: list[tuple[str, QWidget]]) -> QGroupBox:
    box = QGroupBox(title)
    layout = QFormLayout(box)
    for label, widget in rows:
        layout.addRow(label, widget)
    return box


def _refresh_multigrid_hint(window) -> None:
    hint = getattr(window, "_multigrid_level_hint", None)
    if hint is None:
        return

    try:
        geometry_workspace = window.widgets.get("geometry.solidsEditor")
        geometry_document = geometry_workspace.current_geometry_document() if geometry_workspace is not None else None
        if not isinstance(geometry_document, dict):
            hint.setText("MG level limit unavailable until a valid geometry is loaded.")
            return

        domain = geometry_document.get("domain")
        if not isinstance(domain, dict):
            hint.setText("MG level limit unavailable until geometry.domain is valid.")
            return

        support = multigrid_level_support(
            float(geometry_document.get("meshSizeMeters", 0.0)),
            float(domain.get("xSizeMeters", 0.0)),
            float(domain.get("ySizeMeters", 0.0)),
            float(domain.get("zSizeMeters", 0.0)),
        )
        counts = support["nodeCounts"]
        max_levels = int(support["maxLevels"])
        requested_levels = int(window.widgets["run.solver.multigrid.levels"].value())
        if requested_levels > max_levels:
            status = f"Requested {requested_levels} is too high."
        else:
            status = f"Requested {requested_levels} is allowed."
        hint.setText(
            f"Mesh nodes: {counts[0]} x {counts[1]} x {counts[2]}. "
            f"Max allowed MG levels: {max_levels}. {status} "
            "More levels are not always better; stop once the coarse-grid hierarchy is deep enough to help convergence without adding unnecessary overhead."
        )
    except Exception:
        hint.setText("MG level limit unavailable until geometry and mesh values are valid.")


def _sync_solver_visibility(window) -> None:
    solver_type = window.widgets["run.solverType"].currentText().strip() or "bicgstab"
    is_bicgstab = solver_type == "bicgstab"
    window._bicgstab_solver_box.setVisible(is_bicgstab)
    window._multigrid_solver_box.setVisible(not is_bicgstab)
    _refresh_multigrid_hint(window)
    window.schedule_preview_refresh()


def _sync_schedule_enabled(window) -> None:
    """Grey out the schedule's tolerances unless the schedule itself is on.

    The values stay in the form and are still written out, so toggling the checkbox off and
    on again does not lose what the user typed; they are only made non-editable so it is
    obvious they have no effect.
    """
    enabled = window.widgets["run.solver.toleranceSchedule.enabled"].isChecked()
    for key in (
        "run.solver.toleranceSchedule.earlyEps",
        "run.solver.toleranceSchedule.earlyNewtonEps",
        "run.solver.toleranceSchedule.tightenForLastIterations",
    ):
        window.widgets[key].setEnabled(enabled)
    window.schedule_preview_refresh()


def _reserved_cpus(server_command: str) -> int | None:
    """Cores the server command reserves, or None when it does not say.

    Only the Slurm spellings that actually appear in these launchers are recognised:
    anything else is reported as unknown rather than guessed at, because a wrong number
    here would produce a confident and misleading warning.
    """
    tokens = server_command.split()
    for index, token in enumerate(tokens):
        value = None
        for flag in ("--cpus-per-task", "-c"):
            if token == flag and index + 1 < len(tokens):
                value = tokens[index + 1]
            elif token.startswith(flag + "="):
                value = token.split("=", 1)[1]
        if value is not None:
            try:
                return int(value)
            except ValueError:
                return None
    return None


def _sync_thread_count_hint(window) -> None:
    """Say what the thread setting will do, and flag it against the cores reserved."""
    threads = int(window.widgets["run.threadCount"].value())
    reserved = _reserved_cpus(window.widgets["execution.serverCommand"].text().strip())

    if threads <= 0:
        message = (
            "Not written to the case. The runtime then uses a single thread, so a job that "
            "reserves several cores leaves all but one idle."
        )
        if reserved is not None and reserved > 1:
            message += " The server command reserves {} cores.".format(reserved)
    elif reserved is None:
        message = "{} threads. The server command does not say how many cores it reserves.".format(threads)
    elif threads > reserved:
        message = (
            "{} threads but the server command reserves only {} cores: the threads will "
            "contend for them and the run gets slower, not faster.".format(threads, reserved)
        )
    elif threads < reserved:
        message = (
            "{} threads against {} cores reserved: {} would sit idle.".format(
                threads, reserved, reserved - threads
            )
        )
    else:
        message = "{} threads, matching the cores the server command reserves.".format(threads)
    window._thread_count_hint.setText(message)


def build_form(window) -> QFormLayout:
    layout = QFormLayout()
    window.widgets["run.iterations"] = QSpinBox()
    window.widgets["run.iterations"].setRange(1, 10000)
    # Trajectory tracing is the bulk of the run time and threads well, but the runtime
    # defaults to a single thread, so a case that does not set this leaves every core but
    # one idle however many Slurm was asked for. 0 keeps the key out of the authoring JSON
    # entirely, so an untouched case materializes exactly as it did before this existed.
    window.widgets["run.threadCount"] = QSpinBox()
    window.widgets["run.threadCount"].setRange(0, 128)
    window.widgets["run.threadCount"].setToolTip(
        "Threads used for field solving and trajectory tracing. Match it to the cores the "
        "job actually reserves (--cpus-per-task in the server command); asking Slurm for "
        "cores without setting this leaves them idle, and setting it higher than the "
        "reservation oversubscribes them. Leave at 0 to omit the setting, which the "
        "runtime treats as one thread."
    )
    window._thread_count_hint = QLabel()
    window._thread_count_hint.setWordWrap(True)
    window._thread_count_hint.setStyleSheet("color: #666; font-size: 11px;")
    solver_type = QComboBox()
    solver_type.setEditable(True)
    solver_type.addItems(["bicgstab", "multigrid"])
    window.widgets["run.solverType"] = solver_type
    window.widgets["run.solver.bicgstab.eps"] = window._double_spin(1.0e-9, 1.0, 8, 1.0e-4)
    window.widgets["run.solver.bicgstab.maxIterations"] = QSpinBox()
    window.widgets["run.solver.bicgstab.maxIterations"].setRange(1, 1000000)
    window.widgets["run.solver.bicgstab.newtonEps"] = window._double_spin(1.0e-9, 1.0, 8, 1.0e-4)
    window.widgets["run.solver.bicgstab.newtonMaxIterations"] = QSpinBox()
    window.widgets["run.solver.bicgstab.newtonMaxIterations"].setRange(1, 1000000)
    window.widgets["run.solver.bicgstab.globallyConvergentNewton"] = QCheckBox("Enable globally convergent Newton")
    window.widgets["run.solver.multigrid.levels"] = QSpinBox()
    window.widgets["run.solver.multigrid.levels"].setRange(1, 32)
    window.widgets["run.solver.multigrid.mgTolerance"] = window._double_spin(1.0e-9, 1.0, 8, 1.0e-4)
    window.widgets["run.solver.multigrid.maxCycles"] = QSpinBox()
    window.widgets["run.solver.multigrid.maxCycles"].setRange(1, 1000000)
    window.widgets["run.solver.multigrid.gamma"] = QSpinBox()
    window.widgets["run.solver.multigrid.gamma"].setRange(1, 16)
    window.widgets["run.solver.multigrid.preSmooth"] = QSpinBox()
    window.widgets["run.solver.multigrid.preSmooth"].setRange(1, 1000)
    window.widgets["run.solver.multigrid.postSmooth"] = QSpinBox()
    window.widgets["run.solver.multigrid.postSmooth"].setRange(1, 1000)
    window.widgets["run.solver.multigrid.coarseRelaxation"] = window._double_spin(0.1, 3.0, 4, 1.7)
    window.widgets["run.solver.multigrid.coarseMaxIterations"] = QSpinBox()
    window.widgets["run.solver.multigrid.coarseMaxIterations"].setRange(1, 1000000)
    window.widgets["run.solver.multigrid.localPlasmaMaxIterations"] = QSpinBox()
    window.widgets["run.solver.multigrid.localPlasmaMaxIterations"].setRange(1, 1000000)
    window.widgets["execution.serverCommand"] = QLineEdit()
    window.widgets["execution.serverCommand"].setPlaceholderText("srun --pty /bin/bash")
    window.widgets["execution.serverCommand"].setToolTip(
        "Optional shell-launch command used to open a remote or cluster shell before running NegAccelExec. "
        "The GUI appends '-lc <simulation command>' to this shell launcher."
    )
    window._multigrid_level_hint = QLabel()
    window._multigrid_level_hint.setWordWrap(True)

    # --- Convergence-path options -------------------------------------------------------
    # Both change how the Picard loop reaches the self-consistent state, not the state
    # itself, and both default to off so existing cases are untouched until asked.
    window.widgets["run.solver.toleranceSchedule.enabled"] = QCheckBox(
        "Solve early iterations at a looser tolerance"
    )
    window.widgets["run.solver.toleranceSchedule.enabled"].setToolTip(
        "The outer loop re-solves the field and retraces the particles every iteration, so "
        "every intermediate potential is discarded. Solving those to the full tolerance is "
        "wasted work. The trailing iterations below always use the authored tolerances, so "
        "the converged result is unchanged.\n\n"
        "Measured on a 1 mm, 15.2 M node case: Poisson time 5519 s -> 2984 s (-46 %), with "
        "the final current agreeing to 0.24 % and the divergence plateau to 0.75 %."
    )
    window.widgets["run.solver.toleranceSchedule.earlyEps"] = window._double_spin(1.0e-9, 1.0, 8, 1.0e-3)
    window.widgets["run.solver.toleranceSchedule.earlyEps"].setToolTip(
        "Linear-solve tolerance for the early iterations. Clamped at runtime so it can only "
        "ever be looser than the solver's own residual tolerance, never tighter."
    )
    window.widgets["run.solver.toleranceSchedule.earlyNewtonEps"] = window._double_spin(1.0e-9, 1.0, 8, 1.0e-2)
    window.widgets["run.solver.toleranceSchedule.earlyNewtonEps"].setToolTip(
        "Newton tolerance for the early iterations, clamped the same way. BiCGSTAB only: the "
        "multigrid solver has no Newton tolerance and uses the early residual tolerance for "
        "its cycle tolerance instead."
    )
    window.widgets["run.solver.toleranceSchedule.tightenForLastIterations"] = QSpinBox()
    window.widgets["run.solver.toleranceSchedule.tightenForLastIterations"].setRange(1, 10000)
    window.widgets["run.solver.toleranceSchedule.tightenForLastIterations"].setToolTip(
        "How many trailing iterations run at the authored tolerances. Cannot be zero: the "
        "last iteration produces every diagnostic, field export and power map, so it is "
        "never loosened."
    )
    window.widgets["run.spaceCharge.dampFirstDeposit"] = QCheckBox(
        "Damp the first space-charge deposit"
    )
    window.widgets["run.spaceCharge.dampFirstDeposit"].setToolTip(
        "The first Poisson solve sees no space charge, so emission is not perveance-limited "
        "and the extracted current overshoots badly. That deposit is normally handed to the "
        "first nonlinear solve at full weight, which is what makes the beam current collapse "
        "to near zero on iteration two before recovering.\n\n"
        "Enabled, the first deposit goes through the same alpha relaxation as every other "
        "one. The converged result is unchanged; the convergence curve becomes monotonic."
    )

    window._convergence_box = _solver_settings_group(
        "Convergence path (does not change the converged result)",
        [
            ("", window.widgets["run.solver.toleranceSchedule.enabled"]),
            ("Early residual tolerance", window.widgets["run.solver.toleranceSchedule.earlyEps"]),
            ("Early Newton tolerance", window.widgets["run.solver.toleranceSchedule.earlyNewtonEps"]),
            ("Tighten for last N iterations",
             window.widgets["run.solver.toleranceSchedule.tightenForLastIterations"]),
            ("", window.widgets["run.spaceCharge.dampFirstDeposit"]),
        ],
    )

    window.widgets["run.alphaCoeff"] = window._double_spin(0.0, 10.0, 4, 0.05)
    window.widgets["run.currentDensityTolerance"] = window._double_spin(0.0, 1000.0, 4, 0.1)
    window.widgets["run.splitDomain"] = QCheckBox("Enable domain split")
    window._bicgstab_solver_box = _solver_settings_group(
        "BiCGSTAB settings",
        [
            ("Residual tolerance", window.widgets["run.solver.bicgstab.eps"]),
            ("Max iterations", window.widgets["run.solver.bicgstab.maxIterations"]),
            ("Newton tolerance", window.widgets["run.solver.bicgstab.newtonEps"]),
            ("Newton max iterations", window.widgets["run.solver.bicgstab.newtonMaxIterations"]),
            ("", window.widgets["run.solver.bicgstab.globallyConvergentNewton"]),
        ],
    )
    window._multigrid_solver_box = _solver_settings_group(
        "Multigrid settings",
        [
            ("Levels", window.widgets["run.solver.multigrid.levels"]),
            ("MG tolerance", window.widgets["run.solver.multigrid.mgTolerance"]),
            ("Max cycles", window.widgets["run.solver.multigrid.maxCycles"]),
            ("Gamma", window.widgets["run.solver.multigrid.gamma"]),
            ("Pre-smoothing rounds", window.widgets["run.solver.multigrid.preSmooth"]),
            ("Post-smoothing rounds", window.widgets["run.solver.multigrid.postSmooth"]),
            ("Coarse relaxation", window.widgets["run.solver.multigrid.coarseRelaxation"]),
            ("Coarse max iterations", window.widgets["run.solver.multigrid.coarseMaxIterations"]),
            ("Local plasma max iterations", window.widgets["run.solver.multigrid.localPlasmaMaxIterations"]),
            ("Level feasibility", window._multigrid_level_hint),
        ],
    )
    # The spin box has to be the field widget of its own row, not nested in a wrapper:
    # _decorate_new_numeric_rows only wraps rows whose field IS a spin box, so nesting it
    # would skip the parameterized editor every other numeric field on this tab gets.
    # The hint therefore goes on its own row, as the multigrid level hint does.
    layout.addRow("Iterations", window.widgets["run.iterations"])
    layout.addRow("Thread count", window.widgets["run.threadCount"])
    layout.addRow("", window._thread_count_hint)
    layout.addRow("Solver type", window.widgets["run.solverType"])
    layout.addRow(window._bicgstab_solver_box)
    layout.addRow(window._multigrid_solver_box)
    layout.addRow(window._convergence_box)
    layout.addRow("Alpha coefficient", window.widgets["run.alphaCoeff"])
    layout.addRow("Current density tolerance", window.widgets["run.currentDensityTolerance"])
    layout.addRow(window.widgets["run.splitDomain"])
    solver_type.currentTextChanged.connect(lambda _text: _sync_solver_visibility(window))
    window.widgets["run.solver.multigrid.levels"].valueChanged.connect(lambda _value: _refresh_multigrid_hint(window))
    window.widgets["run.solver.toleranceSchedule.enabled"].toggled.connect(
        lambda _checked: _sync_schedule_enabled(window)
    )
    window.widgets["run.threadCount"].valueChanged.connect(
        lambda _value: _sync_thread_count_hint(window)
    )
    # The hint compares the thread count against the cores the launcher reserves, so it
    # has to refresh when either side changes.
    window.widgets["execution.serverCommand"].textChanged.connect(
        lambda _text: _sync_thread_count_hint(window)
    )
    _sync_solver_visibility(window)
    _sync_schedule_enabled(window)
    _sync_thread_count_hint(window)

    runtime_help = QLabel(
        "Run Simulation first generates a runtime JSON here from the current authoring form, then launches NegAccelExec with that file."
    )
    runtime_help.setWordWrap(True)
    runtime_wrapper = QWidget()
    runtime_wrapper_layout = QVBoxLayout(runtime_wrapper)
    runtime_wrapper_layout.setContentsMargins(0, 0, 0, 0)
    runtime_wrapper_layout.setSpacing(4)
    runtime_wrapper_layout.addWidget(window.runtime_path_edit)
    runtime_wrapper_layout.addWidget(runtime_help)
    layout.addRow("Generated runtime JSON", runtime_wrapper)
    layout.addRow("Command to run on server", window.widgets["execution.serverCommand"])

    materialize_button_row = QHBoxLayout()
    materialize_button_row.addWidget(window.materialize_button)
    materialize_button_row.addStretch(1)
    materialize_button_wrapper = QWidget()
    materialize_button_wrapper.setLayout(materialize_button_row)
    layout.addRow("", materialize_button_wrapper)
    return layout


def populate(window, spec: dict[str, object]) -> None:
    window.widgets["run.iterations"].setValue(int(nested_get(spec, "run", "iterations", default=4)))
    window.widgets["run.threadCount"].setValue(int(nested_get(spec, "run", "threadCount", default=0) or 0))
    set_combo_value(window.widgets["run.solverType"], str(nested_get(spec, "run", "solver", "type", default="bicgstab")))
    window.widgets["run.solver.bicgstab.eps"].setValue(
        float(nested_get(spec, "run", "solver", "bicgstab", "eps", default=1.0e-4))
    )
    window.widgets["run.solver.bicgstab.maxIterations"].setValue(
        int(nested_get(spec, "run", "solver", "bicgstab", "maxIterations", default=10000))
    )
    window.widgets["run.solver.bicgstab.newtonEps"].setValue(
        float(nested_get(spec, "run", "solver", "bicgstab", "newtonEps", default=1.0e-4))
    )
    window.widgets["run.solver.bicgstab.newtonMaxIterations"].setValue(
        int(nested_get(spec, "run", "solver", "bicgstab", "newtonMaxIterations", default=10))
    )
    window.widgets["run.solver.bicgstab.globallyConvergentNewton"].setChecked(
        bool(nested_get(spec, "run", "solver", "bicgstab", "globallyConvergentNewton", default=True))
    )
    window.widgets["run.solver.multigrid.levels"].setValue(
        int(nested_get(spec, "run", "solver", "multigrid", "levels", default=1))
    )
    window.widgets["run.solver.multigrid.mgTolerance"].setValue(
        float(nested_get(spec, "run", "solver", "multigrid", "mgTolerance", default=1.0e-4))
    )
    window.widgets["run.solver.multigrid.maxCycles"].setValue(
        int(nested_get(spec, "run", "solver", "multigrid", "maxCycles", default=100))
    )
    window.widgets["run.solver.multigrid.gamma"].setValue(
        int(nested_get(spec, "run", "solver", "multigrid", "gamma", default=1))
    )
    window.widgets["run.solver.multigrid.preSmooth"].setValue(
        int(nested_get(spec, "run", "solver", "multigrid", "preSmooth", default=5))
    )
    window.widgets["run.solver.multigrid.postSmooth"].setValue(
        int(nested_get(spec, "run", "solver", "multigrid", "postSmooth", default=5))
    )
    window.widgets["run.solver.multigrid.coarseRelaxation"].setValue(
        float(nested_get(spec, "run", "solver", "multigrid", "coarseRelaxation", default=1.7))
    )
    window.widgets["run.solver.multigrid.coarseMaxIterations"].setValue(
        int(nested_get(spec, "run", "solver", "multigrid", "coarseMaxIterations", default=10000))
    )
    window.widgets["run.solver.multigrid.localPlasmaMaxIterations"].setValue(
        int(nested_get(spec, "run", "solver", "multigrid", "localPlasmaMaxIterations", default=1))
    )
    # Defaults here must match the C++ defaults, so a case file that omits the block shows
    # the form in the state it would actually run in.
    window.widgets["run.solver.toleranceSchedule.enabled"].setChecked(
        bool(nested_get(spec, "run", "solver", "toleranceSchedule", "enabled", default=False))
    )
    window.widgets["run.solver.toleranceSchedule.earlyEps"].setValue(
        float(nested_get(spec, "run", "solver", "toleranceSchedule", "earlyEps", default=1.0e-3))
    )
    window.widgets["run.solver.toleranceSchedule.earlyNewtonEps"].setValue(
        float(nested_get(spec, "run", "solver", "toleranceSchedule", "earlyNewtonEps", default=1.0e-2))
    )
    window.widgets["run.solver.toleranceSchedule.tightenForLastIterations"].setValue(
        int(nested_get(spec, "run", "solver", "toleranceSchedule", "tightenForLastIterations", default=5))
    )
    window.widgets["run.spaceCharge.dampFirstDeposit"].setChecked(
        bool(nested_get(spec, "run", "spaceCharge", "dampFirstDeposit", default=False))
    )
    window.widgets["run.alphaCoeff"].setValue(float(nested_get(spec, "run", "spaceCharge", "alphaCoeff", default=0.5)))
    window.widgets["run.currentDensityTolerance"].setValue(
        float(nested_get(spec, "run", "convergence", "currentDensityTolerance", default=1.0))
    )
    window.widgets["run.splitDomain"].setChecked(
        bool(nested_get(spec, "run", "domainDecomposition", "splitDomain", default=False))
    )
    window.widgets["execution.serverCommand"].setText(
        str(nested_get(spec, "execution", "serverCommand", default=""))
    )
    _refresh_multigrid_hint(window)
    _sync_solver_visibility(window)
    _sync_schedule_enabled(window)


def collect(window, spec: dict[str, object]) -> None:
    run = spec.setdefault("run", {})
    run["iterations"] = int(window.widgets["run.iterations"].value())
    # Written only when set, and removed when cleared back to 0, so a case that never asks
    # for threads keeps the authoring JSON it had before this control existed.
    thread_count = int(window.widgets["run.threadCount"].value())
    if thread_count > 0:
        run["threadCount"] = thread_count
    else:
        run.pop("threadCount", None)
    solver = run.setdefault("solver", {})
    solver["type"] = window.widgets["run.solverType"].currentText().strip() or "bicgstab"
    solver["bicgstab"] = {
        "eps": float(window.widgets["run.solver.bicgstab.eps"].value()),
        "maxIterations": int(window.widgets["run.solver.bicgstab.maxIterations"].value()),
        "newtonEps": float(window.widgets["run.solver.bicgstab.newtonEps"].value()),
        "newtonMaxIterations": int(window.widgets["run.solver.bicgstab.newtonMaxIterations"].value()),
        "globallyConvergentNewton": window.widgets["run.solver.bicgstab.globallyConvergentNewton"].isChecked(),
    }
    solver["multigrid"] = {
        "levels": int(window.widgets["run.solver.multigrid.levels"].value()),
        "mgTolerance": float(window.widgets["run.solver.multigrid.mgTolerance"].value()),
        "maxCycles": int(window.widgets["run.solver.multigrid.maxCycles"].value()),
        "gamma": int(window.widgets["run.solver.multigrid.gamma"].value()),
        "preSmooth": int(window.widgets["run.solver.multigrid.preSmooth"].value()),
        "postSmooth": int(window.widgets["run.solver.multigrid.postSmooth"].value()),
        "coarseRelaxation": float(window.widgets["run.solver.multigrid.coarseRelaxation"].value()),
        "coarseMaxIterations": int(window.widgets["run.solver.multigrid.coarseMaxIterations"].value()),
        "localPlasmaMaxIterations": int(window.widgets["run.solver.multigrid.localPlasmaMaxIterations"].value()),
    }
    # Written only when switched on, so an authoring file that never touched these options
    # stays exactly as it was and keeps producing the runtime JSON it produced before.
    if window.widgets["run.solver.toleranceSchedule.enabled"].isChecked():
        solver["toleranceSchedule"] = {
            "enabled": True,
            "earlyEps": float(window.widgets["run.solver.toleranceSchedule.earlyEps"].value()),
            "earlyNewtonEps": float(
                window.widgets["run.solver.toleranceSchedule.earlyNewtonEps"].value()
            ),
            "tightenForLastIterations": int(
                window.widgets["run.solver.toleranceSchedule.tightenForLastIterations"].value()
            ),
        }
    else:
        solver.pop("toleranceSchedule", None)

    space_charge = run.setdefault("spaceCharge", {})
    space_charge["alphaCoeff"] = float(window.widgets["run.alphaCoeff"].value())
    if window.widgets["run.spaceCharge.dampFirstDeposit"].isChecked():
        space_charge["dampFirstDeposit"] = True
    else:
        space_charge.pop("dampFirstDeposit", None)
    convergence = run.setdefault("convergence", {})
    convergence["currentDensityTolerance"] = float(window.widgets["run.currentDensityTolerance"].value())
    domain_decomposition = run.setdefault("domainDecomposition", {})
    domain_decomposition["splitDomain"] = window.widgets["run.splitDomain"].isChecked()

    server_command = window.widgets["execution.serverCommand"].text().strip()
    execution = spec.get("execution")
    if server_command:
        if not isinstance(execution, dict):
            execution = {}
            spec["execution"] = execution
        execution["serverCommand"] = server_command
    else:
        if isinstance(execution, dict):
            execution.pop("serverCommand", None)
            if not execution:
                spec.pop("execution", None)

    _refresh_multigrid_hint(window)
