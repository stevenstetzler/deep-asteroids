"""
Human/automatic vetting labels on results. See ``publish/vetting.py``.
"""
from sqlalchemy import CheckConstraint, Column, DateTime, ForeignKey, Index, Integer, String

from deep_asteroids.database.models import Base

# ``cleared``: passes the putative-real cut. ``vetted``: a human looked at it and said it is real.
# Only ``vetted`` results are exported for submission (``publish/ades.py``).
STATUSES = ("cleared", "vetted")


class ResultVetting(Base):
    """One label applied to one find-asteroids ``result``.

    Append-only: a result's current status is its newest row (highest ``id``), so the history of who
    labeled what, and when, is kept. A result with no row is unlabeled."""

    __tablename__ = "result_vetting"
    __table_args__ = (
        CheckConstraint("status IN ('cleared', 'vetted')", name="ck_result_vetting_status"),
        Index("ix_result_vetting_result_id_id", "result_id", "id"),
    )

    id = Column(Integer, primary_key=True)
    result_id = Column(Integer, ForeignKey("result.id"), nullable=False)
    status = Column(String, nullable=False)
    vetter = Column(String)
    notes = Column(String)
    created_at = Column(DateTime, nullable=False)
