"""API minima di avanzamento (no-op): compatibile con gli script che importano progress."""

from __future__ import annotations

from pathlib import Path

from config import rel_path


def load_state() -> dict:
    return {
        "project_status": "completed",
        "current_phase": "",
        "current_task": "",
        "next_action": "",
        "blockers": [],
        "tasks": [],
        "log": [],
        "artifacts": [],
    }


def save_state(state: dict) -> None:
    del state


def append_log(state: dict, message: str) -> None:
    log = state.setdefault("log", [])
    log.append(message)
    state["log"] = log[-50:]


def set_task_status(state: dict, task_id: str, status: str) -> None:
    del task_id, status, state


def add_artifacts(state: dict, paths: list[str | Path]) -> None:
    arts = state.setdefault("artifacts", [])
    for p in paths:
        s = rel_path(p)
        if s not in arts:
            arts.append(s)


def bump_phase(
    state: dict,
    phase: str,
    task: str,
    next_action: str,
    log_msg: str | None = None,
) -> None:
    state["current_phase"] = phase
    state["current_task"] = task
    state["next_action"] = next_action
    if log_msg:
        append_log(state, log_msg)
