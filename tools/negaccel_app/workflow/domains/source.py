"""Particle builders for workflow materialization."""

from __future__ import annotations

from typing import Any

from ...particles import BUILTIN_PARTICLE_KINDS, get_particle_kind_family
from ..common import WorkflowError, require_number, require_object, require_string
from .beamlets import (
    beamlet_offsets,
    expand_sources_over_beamlets,
    normalize_beamlet_pattern,
)


SUPPORTED_PLASMA_MODELS = {"nsimp", "shield"}
# "uniform" is a rectangle, "cylindrical" a disc. Both map to sibling IBSimu
# emitters that sample identically and accumulate the same plasma reference
# density; only the footprint of the emission plane differs.
SUPPORTED_SOURCE_MODELS = {"uniform", "cylindrical"}


def build_particle_sources(particle_source: dict[str, Any]) -> dict[str, Any]:
    negative_ion_beam: dict[str, Any] = {
        "species": particle_source.get("species", "H-"),
        "chargeState": float(particle_source.get("chargeState", -1)),
        "massU": require_number(particle_source, "massU", "particleSource"),
        "currentDensityAm2": require_number(particle_source, "currentDensityAm2", "particleSource"),
        "perpendicularTemperatureEV": float(particle_source.get("perpendicularTemperatureEV", 0.0)),
        "axialEnergyEV": require_number(particle_source, "axialEnergyEV", "particleSource"),
        "sourceModel": particle_source.get("sourceModel", "uniform"),
    }

    if "parallelTemperatureEV" in particle_source:
        negative_ion_beam["parallelTemperatureEV"] = float(particle_source["parallelTemperatureEV"])
    if "plasmaPotentialVolts" in particle_source:
        negative_ion_beam["plasmaPotentialVolts"] = float(particle_source["plasmaPotentialVolts"])
    if "electronsModelWeight" in particle_source:
        negative_ion_beam["electronsModelWeight"] = float(particle_source["electronsModelWeight"])

    return {
        "negativeIonBeam": negative_ion_beam,
    }


def build_particle_configuration(particles: dict[str, Any]) -> dict[str, Any]:
    runtime_particle_types, particle_type_lookup = build_particle_types(particles)
    runtime_particle_sources = build_runtime_particle_sources(particles, particle_type_lookup)

    # Multi-beamlet extraction. Expanding here, after the per-source validation, means the
    # runtime case holds plain particleSources entries exactly as a hand-written multi-source
    # case would -- the C++ runtime already loops over them, so it needs no notion of a
    # beamlet lattice. Absent or disabled, the source list is untouched.
    beamlet_pattern = normalize_beamlet_pattern(particles.get("beamlets"))
    if beamlet_pattern is not None:
        runtime_particle_sources = expand_sources_over_beamlets(
            runtime_particle_sources, beamlet_pattern
        )

    return {
        "particleTypes": runtime_particle_types,
        "particleSources": runtime_particle_sources,
        "plasma": build_particle_plasma(particles),
        "particleCount": sum(source["particleCount"] for source in runtime_particle_sources),
        # None when no halo was asked for; the caller then omits the block entirely.
        "beamHalo": build_beam_halo(particles),
        # None for a single-beamlet case; carried for the run log and the GUI summary.
        "beamlets": beamlet_pattern,
        # How many copies each source became. The runtime divides the plasma reference
        # density by this, because IBSimu accumulates J/v once per source.
        "beamletCount": (
            len(beamlet_offsets(beamlet_pattern)) if beamlet_pattern is not None else 1
        ),
    }


def build_beam_halo(particles: dict[str, Any]) -> dict[str, Any] | None:
    """Normalise the optional beam-halo block.

    Returns None when the authoring spec does not ask for a halo, so the runtime case omits
    the block entirely and the C++ default (disabled) applies. A halo must never appear
    because of a defaulting accident.

    Validation mirrors the runtime: the fraction is rejected rather than clamped, because a
    value outside the band is no longer the model of Pimazzoni et al. and silently correcting
    it would hide that the case has stopped representing what its author asked for.
    """
    halo = particles.get("halo")
    if not isinstance(halo, dict) or not halo.get("enabled", False):
        return None

    fraction = halo.get("currentFractionPercent", 8.0)
    if isinstance(fraction, bool) or not isinstance(fraction, (int, float)):
        raise WorkflowError("particles.halo.currentFractionPercent must be numeric")
    if not 0.0 < float(fraction) <= 50.0:
        raise WorkflowError(
            "particles.halo.currentFractionPercent must be in (0, 50]; the reference model "
            "of Pimazzoni et al., Fus. Eng. Des. 192 (2023) 113621 uses 8"
        )

    energy = halo.get("axialEnergyEV", 4.0)
    if isinstance(energy, bool) or not isinstance(energy, (int, float)) or float(energy) <= 0.0:
        raise WorkflowError("particles.halo.axialEnergyEV must be a positive number")

    return {
        "enabled": True,
        "currentFractionPercent": float(fraction),
        "axialEnergyEV": float(energy),
    }


def build_particle_types(particles: dict[str, Any]) -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]:
    raw_types = particles.get("types")
    if not isinstance(raw_types, list) or not raw_types:
        raise WorkflowError("particles requires a non-empty array 'types'")

    runtime_particle_types: list[dict[str, Any]] = []
    particle_type_lookup: dict[str, dict[str, Any]] = {}

    for index, raw_type in enumerate(raw_types):
        context = f"particles.types[{index}]"
        if not isinstance(raw_type, dict):
            raise WorkflowError(f"{context} must be an object")

        type_id = require_string(raw_type, "id", context)
        if type_id in particle_type_lookup:
            raise WorkflowError(f"Duplicate particle type id '{type_id}'")

        kind = require_string(raw_type, "kind", context)
        if kind not in BUILTIN_PARTICLE_KINDS:
            supported = ", ".join(sorted(BUILTIN_PARTICLE_KINDS))
            raise WorkflowError(f"Unsupported {context}.kind '{kind}'. Supported kinds: {supported}")

        kind_definition = BUILTIN_PARTICLE_KINDS[kind]
        runtime_particle_type = {
            "id": type_id,
            "kind": kind_definition.kind,
            "name": str(raw_type.get("name") or kind_definition.label),
            "chargeState": kind_definition.charge_state,
            "massU": kind_definition.mass_u,
            "sourceable": kind_definition.sourceable,
        }

        runtime_particle_types.append(runtime_particle_type)
        particle_type_lookup[type_id] = runtime_particle_type

    return runtime_particle_types, particle_type_lookup


def build_runtime_particle_sources(
    particles: dict[str, Any],
    particle_type_lookup: dict[str, dict[str, Any]],
) -> list[dict[str, Any]]:
    raw_sources = particles.get("sources")
    if not isinstance(raw_sources, list) or not raw_sources:
        raise WorkflowError("particles requires a non-empty array 'sources'")

    runtime_particle_sources: list[dict[str, Any]] = []
    source_ids: set[str] = set()
    heavy_source_families: set[str] = set()

    for index, raw_source in enumerate(raw_sources):
        context = f"particles.sources[{index}]"
        if not isinstance(raw_source, dict):
            raise WorkflowError(f"{context} must be an object")

        source_id = require_string(raw_source, "id", context)
        if source_id in source_ids:
            raise WorkflowError(f"Duplicate particle source id '{source_id}'")
        source_ids.add(source_id)

        particle_type_id = require_string(raw_source, "particleTypeId", context)
        if particle_type_id not in particle_type_lookup:
            raise WorkflowError(f"{context}.particleTypeId references unknown particle type '{particle_type_id}'")

        particle_type = particle_type_lookup[particle_type_id]
        if not bool(particle_type.get("sourceable")):
            raise WorkflowError(
                f"{context}.particleTypeId must reference a sourceable kind; got '{particle_type['kind']}'"
            )

        source_model = str(raw_source.get("sourceModel", "uniform") or "uniform")
        if source_model not in SUPPORTED_SOURCE_MODELS:
            supported = ", ".join(sorted(SUPPORTED_SOURCE_MODELS))
            raise WorkflowError(f"Unsupported {context}.sourceModel '{source_model}'. Supported models: {supported}")

        particle_count = _require_positive_integer(raw_source, "particleCount", context)
        current_density = require_number(raw_source, "currentDensityAm2", context)
        axial_energy = require_number(raw_source, "axialEnergyEV", context)
        uniform = require_object(raw_source, "uniform", context)

        # Emission footprint, read according to the model. A cylindrical source emits from a
        # disc and has no rectangle; carrying both would leave it ambiguous which one the
        # runtime uses, so each model accepts only its own keys.
        cylindrical = source_model == "cylindrical"
        radius = None
        width = height = None
        if cylindrical:
            radius = require_number(uniform, "radiusMeters", f"{context}.uniform")
            if radius <= 0.0:
                raise WorkflowError(f"{context}.uniform.radiusMeters must be greater than zero")
            if "widthMeters" in uniform or "heightMeters" in uniform:
                raise WorkflowError(
                    f"{context}.uniform has both radiusMeters and widthMeters/heightMeters; a "
                    "cylindrical source emits from the disc, so remove the rectangle"
                )
        else:
            width = require_number(uniform, "widthMeters", f"{context}.uniform")
            height = require_number(uniform, "heightMeters", f"{context}.uniform")
            if width <= 0.0:
                raise WorkflowError(f"{context}.uniform.widthMeters must be greater than zero")
            if height <= 0.0:
                raise WorkflowError(f"{context}.uniform.heightMeters must be greater than zero")
            if "radiusMeters" in uniform:
                raise WorkflowError(
                    f"{context}.uniform has radiusMeters but sourceModel is '{source_model}'; set "
                    "sourceModel to 'cylindrical' to emit from the disc"
                )

        center = _require_number_vector(uniform, "centerMeters", 3, f"{context}.uniform")
        main_direction = _require_number_vector(uniform, "mainDirection", 3, f"{context}.uniform")
        in_plane_reference = _require_number_vector(
            uniform,
            "inPlaneReferenceDirection",
            3,
            f"{context}.uniform",
        )
        _require_non_zero_vector(main_direction, f"{context}.uniform.mainDirection")
        _require_non_zero_vector(in_plane_reference, f"{context}.uniform.inPlaneReferenceDirection")

        runtime_particle_sources.append(
            {
                "id": source_id,
                "name": str(raw_source.get("name") or source_id),
                "particleTypeId": particle_type_id,
                "kind": particle_type["kind"],
                "chargeState": float(particle_type["chargeState"]),
                "massU": float(particle_type["massU"]),
                "particleCount": particle_count,
                "currentDensityAm2": float(current_density),
                "perpendicularTemperatureEV": float(raw_source.get("perpendicularTemperatureEV", 0.0)),
                "parallelTemperatureEV": float(raw_source.get("parallelTemperatureEV", 0.0)),
                "axialEnergyEV": float(axial_energy),
                "sourceModel": source_model,
                "uniform": dict(
                    {
                        "centerMeters": center,
                        "mainDirection": main_direction,
                        "inPlaneReferenceDirection": in_plane_reference,
                    },
                    **({"radiusMeters": float(radius)} if cylindrical
                       else {"widthMeters": float(width), "heightMeters": float(height)}),
                ),
            }
        )

        source_family = get_particle_kind_family(str(particle_type["kind"]))
        if source_family is not None:
            heavy_source_families.add(source_family)

    if len(heavy_source_families) > 1:
        supported = ", ".join(sorted(heavy_source_families))
        raise WorkflowError(
            "Mixed heavy-ion source families are not yet supported on the active runtime path: " + supported
        )

    return runtime_particle_sources


def build_particle_plasma(particles: dict[str, Any]) -> dict[str, Any]:
    plasma = require_object(particles, "plasma", "particles")
    model = str(plasma.get("model", "nsimp") or "nsimp")
    if model not in SUPPORTED_PLASMA_MODELS:
        supported = ", ".join(sorted(SUPPORTED_PLASMA_MODELS))
        raise WorkflowError(f"Unsupported particles.plasma.model '{model}'. Supported models: {supported}")

    runtime_plasma = {
        "plasmaModel": model,
        "initialPlasmaMaxZMeters": 7.0e-3,
    }
    if "initialPlasmaMaxZMeters" in plasma:
        runtime_plasma["initialPlasmaMaxZMeters"] = float(
            require_number(plasma, "initialPlasmaMaxZMeters", "particles.plasma")
        )
    if model == "nsimp":
        runtime_plasma["positiveIonTemperatureEV"] = float(
            require_number(plasma, "positiveIonTemperatureEV", "particles.plasma")
        )
        runtime_plasma["plasmaPotentialVolts"] = float(
            require_number(plasma, "plasmaPotentialVolts", "particles.plasma")
        )
    else:
        runtime_plasma["tanhWidthEV"] = float(require_number(plasma, "tanhWidthEV", "particles.plasma"))
        runtime_plasma["meniscusVoltageVolts"] = float(
            require_number(plasma, "meniscusVoltageVolts", "particles.plasma")
        )

    forced = plasma.get("forcedPotentialVolume")
    if isinstance(forced, dict):
        # Carried through verbatim so the runtime config keeps the same shape the C++
        # reads (simulation.solver.forcedPotentialVolume). Only the keys that are
        # present are emitted: SimulationParameters leaves the rest at its own
        # defaults, and writing them here would hide a later change to those.
        runtime_forced: dict[str, Any] = {}
        if "enabled" in forced:
            runtime_forced["enabled"] = bool(forced["enabled"])
        if "potentialV" in forced:
            runtime_forced["potentialV"] = float(
                require_number(forced, "potentialV", "particles.plasma.forcedPotentialVolume")
            )
        if "maxZMeters" in forced:
            runtime_forced["maxZMeters"] = float(
                require_number(forced, "maxZMeters", "particles.plasma.forcedPotentialVolume")
            )
        if "halfWidthMeters" in forced:
            runtime_forced["halfWidthMeters"] = float(
                require_number(forced, "halfWidthMeters", "particles.plasma.forcedPotentialVolume")
            )
        if runtime_forced:
            runtime_plasma["forcedPotentialVolume"] = runtime_forced

    return runtime_plasma


def _require_positive_integer(document: dict[str, Any], key: str, context: str) -> int:
    value = document.get(key)
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise WorkflowError(f"{context} requires positive integer '{key}'")
    return int(value)


def _require_number_vector(document: dict[str, Any], key: str, length: int, context: str) -> list[float]:
    raw_value = document.get(key)
    if not isinstance(raw_value, list) or len(raw_value) != length:
        raise WorkflowError(f"{context}.{key} must be an array of {length} numbers")

    vector: list[float] = []
    for index, item in enumerate(raw_value):
        if isinstance(item, bool) or not isinstance(item, (int, float)):
            raise WorkflowError(f"{context}.{key}[{index}] must be numeric")
        vector.append(float(item))

    return vector


def _require_non_zero_vector(vector: list[float], context: str) -> None:
    if not any(component != 0.0 for component in vector):
        raise WorkflowError(f"{context} must not be the zero vector")
