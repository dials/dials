from __future__ import annotations

import logging
import re
from datetime import datetime
from typing import Any

import dials.util.log
from dials.util.mp import batch_multi_node_parallel_map, multi_node_parallel_map

RFC3339_PREFIX = r"^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}[+-]\d{2}:\d{2} "


def _make_record(
    level=logging.INFO, msg="test message", created: float | None = None
) -> logging.LogRecord:
    record = logging.LogRecord("dials", level, "test_log.py", 1, msg, (), None)
    if created is not None:
        record.created = created
    return record


def test_LoggingContext():
    # configure logging
    dials.util.log.config(verbosity=2)

    # get some loggers
    idx_logger = logging.getLogger("dials.algorithms.indexing")
    dials_logger = logging.getLogger("dials")

    # check the logging level is as expected
    assert idx_logger.getEffectiveLevel() == logging.DEBUG
    assert dials_logger.getEffectiveLevel() == logging.DEBUG

    # selectively change logging level and check this has worked
    with dials.util.log.LoggingContext(idx_logger, logging.ERROR):
        assert idx_logger.getEffectiveLevel() == logging.ERROR
        assert dials_logger.getEffectiveLevel() == logging.DEBUG

    # check logging levels are as they were before
    assert idx_logger.getEffectiveLevel() == logging.DEBUG
    assert dials_logger.getEffectiveLevel() == logging.DEBUG

    # now check we can pass logger as a string
    with dials.util.log.LoggingContext("dials.algorithms.indexing", logging.WARNING):
        assert idx_logger.getEffectiveLevel() == logging.WARNING
        assert dials_logger.getEffectiveLevel() == logging.DEBUG

    # check logging levels are as they were before
    assert idx_logger.getEffectiveLevel() == logging.DEBUG
    assert dials_logger.getEffectiveLevel() == logging.DEBUG


def log_something(_: Any) -> list[logging.LogRecord]:
    """
    Create a dummy info log record.

    A little dummy function to pass to the dials.util.mp parallel map functions,
    which simply logs a single info message.

    Args:
        _:  Absorb the expected argument and do nothing with it.

    Returns:
        The log records created during the calling of this function.
    """
    test_log_message = "Here's a test log message."
    dials.util.log.config_simple_cached()
    logger = logging.getLogger("dials")
    logger.info(test_log_message)
    (handler,) = logger.handlers
    return handler.records


def test_cached_log_records(caplog):
    # Generate some cached log messages in easy_mp child processes.
    results = multi_node_parallel_map(
        log_something,
        iterable=range(5),
        njobs=2,
        nproc=2,
        cluster_method="multiprocessing",
    )
    # Get all the resulting log records in a single flattened list.
    results = [record for records in results for record in records]

    results_batch = batch_multi_node_parallel_map(
        log_something,
        range(5),
        njobs=2,
        nproc=2,
        cluster_method="multiprocessing",
        callback=lambda _: None,
    )
    # Get all the resulting log records in a single flattened list.
    results_batch = [
        record for batch in results_batch for records in batch for record in records
    ]

    # Check that re-handling the messages in a logger in this process with a
    # threshold severity of WARNING results in no log records being emitted.
    with dials.util.log.LoggingContext("dials", logging.WARNING):
        dials.util.log.rehandle_cached_records(results)
        assert not caplog.records

        dials.util.log.rehandle_cached_records(results_batch)
        assert not caplog.records

    # Check that re-handling the messages in a logger in this process with a
    # threshold severity of INFO results in all the log records being emitted.
    with dials.util.log.LoggingContext("dials", logging.INFO):
        dials.util.log.rehandle_cached_records(results)
        assert caplog.records == results
        caplog.clear()

        dials.util.log.rehandle_cached_records(results_batch)
        assert caplog.records == results_batch
        caplog.clear()


def test_dials_logfile_formatter_rfc3339_timestamp():
    """With timestamp=True, messages are prefixed with the RFC3339 timestamp
    (local time, with UTC offset) of when they were logged, on every line of
    the message."""
    formatter = dials.util.log.DialsLogfileFormatter(timed=0, timestamp=True)
    created = 1764587019.123
    expected_ts = (
        datetime.fromtimestamp(created).astimezone().isoformat(timespec="seconds")
    )

    assert formatter.format(_make_record(created=created)) == (
        f"{expected_ts} test message"
    )

    # Every line of a multi-line message is prefixed
    lines = formatter.format(_make_record(msg="first\nsecond")).split("\n")
    assert all(re.match(RFC3339_PREFIX, line) for line in lines)
    assert lines[1].endswith("second")

    # Warnings retain the WARN: prefix, after the timestamp
    formatted = formatter.format(_make_record(level=logging.WARNING))
    assert re.match(RFC3339_PREFIX + "WARN: test message$", formatted)


def test_dials_logfile_formatter_rfc3339_env_var(monkeypatch):
    """The timestamp prefix can be enabled by the DIALS_LOG_TIMESTAMP
    environment variable."""
    monkeypatch.setenv("DIALS_LOG_TIMESTAMP", "1")
    formatter = dials.util.log.DialsLogfileFormatter(timed=0)
    assert formatter.timestamp
    assert re.match(RFC3339_PREFIX + "test message$", formatter.format(_make_record()))


def test_dials_logfile_formatter_rfc3339_disabled_by_default(monkeypatch):
    """Without the option or the environment variable, no prefix is added."""
    monkeypatch.delenv("DIALS_LOG_TIMESTAMP", raising=False)
    formatter = dials.util.log.DialsLogfileFormatter(timed=0)
    assert not formatter.timestamp
    assert formatter.format(_make_record()) == "test message"
