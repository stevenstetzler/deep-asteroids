"""
Labeling results ``cleared`` / ``vetted`` (#51). See ``database/vetting.py``.

``cleared`` = passes the putative-real cut (``clear_putative_real`` applies it in bulk);
``vetted`` = a human looked at the result and said it is real (``set_status``, one result at a time).
"""
from datetime import datetime, timezone

from find_asteroids.models import Result, Search
from sqlalchemy import func, insert, select

from deep_asteroids.database.vetting import STATUSES, ResultVetting


def _now():
    return datetime.now(timezone.utc).replace(tzinfo=None)


def result_ids_for(session, run_id, result_nums):
    """``{result_num: result.id}`` for ``run_id``'s ``result_nums``; raises ``LookupError`` naming any that don't exist."""
    found = dict(session.execute(
        select(Result.result_num, Result.id).join(Search, Search.id == Result.search_id)
        .where(Search.run_id == run_id, Result.result_num.in_(list(result_nums)))).all())
    missing = sorted(set(result_nums) - set(found))
    if missing:
        raise LookupError(f"run_id {run_id!r} has no result(s) {missing}")
    return found


def set_status(session, result_ids, status, vetter=None, notes=None):
    """Append a ``status`` label to each of ``result_ids``. Commits. Returns the number labeled."""
    if status not in STATUSES:
        raise ValueError(f"status must be one of {STATUSES}, not {status!r}")
    now = _now()
    rows = [{"result_id": int(i), "status": status, "vetter": vetter, "notes": notes, "created_at": now}
            for i in result_ids]
    if rows:
        session.execute(insert(ResultVetting), rows)
        session.commit()
    return len(rows)


def current_statuses(session, result_ids=None):
    """``{result_id: status}``: each labeled result's newest label (unlabeled results are absent)."""
    newest = select(func.max(ResultVetting.id)).group_by(ResultVetting.result_id)
    q = select(ResultVetting.result_id, ResultVetting.status).where(ResultVetting.id.in_(newest))
    if result_ids is not None:
        q = q.where(ResultVetting.result_id.in_([int(i) for i in result_ids]))
    return dict(session.execute(q).all())


def clear_putative_real(session, rows, vetter=None):
    """Label ``cleared`` every putative-real result among ``rows`` (``classify``'s output) that has no
    label yet -- a ``vetted`` result is never downgraded. Commits. Returns ``(n_cleared, n_already_labeled)``."""
    candidates = [r.result_id for r in rows if r.putative_real]
    labeled = current_statuses(session, candidates)
    todo = [i for i in candidates if i not in labeled]
    set_status(session, todo, "cleared", vetter=vetter, notes="passes the putative-real cut")
    return len(todo), len(candidates) - len(todo)
