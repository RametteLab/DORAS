import asyncio
import logging
from pathlib import Path

import pytest
from src.config import DorasParams, Phase
from src.doras_manager import (
    MAX_QUERY_ATTEMPTS,
    NO_ST_FOUND,
    UNKNOWN_ST,
    DorasManager,
)


@pytest.fixture
def mock_params(tmp_path):
    return DorasParams(
        genome_size=5000000,
        selected_db="test_db",
        sample_names=["BC01", "BC02"],
        mlst_genes_path="test_mlst_path",
        fastq_files_path="test_fastq_path",
        output_dir_path=str(tmp_path),
    )


@pytest.fixture
def mock_processor_class(monkeypatch):
    """Mock ExtensionQuery so _setup_processors does not run the real machinery.

    The mock exposes the small subset of attributes used by the query phase
    (DorasManager.fetch_consensus_data_new) and by the novel-ST retry logic.
    """

    class MockQuery:
        def __init__(self, **kwargs):
            self.barcode = kwargs.get("barcode", "BC01")
            self.st = {"ST": UNKNOWN_ST, "final_timepoint": None}
            self.completed = False
            self.query_event = asyncio.Event()
            self.polish_iterations = 0
            self.extension_complete = False

        def initialize_extended_ref(self):
            pass

    monkeypatch.setattr("src.doras_manager.ExtensionQuery", MockQuery)
    return MockQuery


def _manager_for(mock_params, mock_processor_class, barcodes):
    params = mock_params.model_copy(update={"sample_names": barcodes})
    return DorasManager(
        barcodes=params.sample_names,
        folder_path=params.output_dir_path,
        mapq=60,
        overwrite=False,
        clean_up=False,
        target_extension_size=3000,
        params=params,
        logger=logging.getLogger("test_doras_manager"),
    )


def test_doras_manager_initialization(mock_params, mock_processor_class):
    manager = _manager_for(mock_params, mock_processor_class, ["BC01", "BC02"])

    assert manager.barcodes == ["BC01", "BC02"]
    assert manager.output_dir == Path(mock_params.output_dir_path) / "DORAS"
    assert manager.params == mock_params
    assert len(manager.processors) == 2


def test_setup_processors(mock_params, mock_processor_class):
    manager = _manager_for(mock_params, mock_processor_class, ["BC01"])

    assert len(manager.processors) == 1
    assert manager.processors[0].barcode == "BC01"


def test_doras_manager_phase_initialization(mock_params, mock_processor_class):
    params = mock_params.model_copy(update={"sample_names": ["BC01"]})
    manager = DorasManager(
        barcodes=params.sample_names,
        folder_path=params.output_dir_path,
        mapq=60,
        overwrite=False,
        clean_up=False,
        target_extension_size=3000,
        params=params,
        phase=Phase.QUERY_ST,
        logger=logging.getLogger("test_doras_manager"),
    )
    assert manager.phase == Phase.QUERY_ST


# ---------------------------------------------------------------------------
# Novel-ST retry feature: at most MAX_QUERY_ATTEMPTS queries per barcode, where
# re-queries are only allowed after a new polishing step (polish_iterations
# advanced). Polishing steps that happen before the depth threshold is reached
# (query_event) never trigger a query.
# ---------------------------------------------------------------------------


@pytest.mark.asyncio
async def test_known_st_queried_once(mock_params, mock_processor_class, monkeypatch):
    """A known ST is solved on the first query with an identical result."""
    manager = _manager_for(mock_params, mock_processor_class, ["BC01"])
    p = manager.processors[0]
    p.query_event.set()

    calls = []

    async def mock_fetch(params_, bc, is_final_attempt=False):
        calls.append((bc, is_final_attempt))
        return {"Isolate": bc, "ST": "69", "final_timepoint": None}

    monkeypatch.setattr(manager, "fetch_consensus_for_sample", mock_fetch)

    async def fake_sleep(seconds):
        return None

    monkeypatch.setattr("src.doras_manager.asyncio.sleep", fake_sleep)

    result = await manager.fetch_consensus_data_new()

    assert len(calls) == 1
    assert calls[0] == ("BC01", False)
    assert p.st["ST"] == "69"
    assert p.completed is True
    assert result["ST"] == ["69"]


@pytest.mark.asyncio
async def test_novel_st_retried_three_times_then_no_st_found(
    mock_params, mock_processor_class, monkeypatch
):
    """A correct-but-novel allele is queried MAX_QUERY_ATTEMPTS times (once per
    polishing step) and is then marked as finished with NO_ST_FOUND."""
    manager = _manager_for(mock_params, mock_processor_class, ["BC01"])
    p = manager.processors[0]
    p.query_event.set()

    calls = []

    async def mock_fetch(params_, bc, is_final_attempt=False):
        calls.append((bc, is_final_attempt))
        if is_final_attempt:
            return {"Isolate": bc, "ST": NO_ST_FOUND, "final_timepoint": None}
        return {"Isolate": bc, "ST": UNKNOWN_ST, "final_timepoint": None}

    monkeypatch.setattr(manager, "fetch_consensus_for_sample", mock_fetch)

    # Simulate that each sleep lets a new batch of reads be polished, i.e. a
    # polishing step runs and improves the consensus between two queries.
    async def fake_sleep(seconds):
        for proc in manager.processors:
            if not proc.completed:
                proc.polish_iterations += 1

    monkeypatch.setattr("src.doras_manager.asyncio.sleep", fake_sleep)

    result = await manager.fetch_consensus_data_new()

    assert len(calls) == MAX_QUERY_ATTEMPTS
    assert [isfinal for _, isfinal in calls] == [False, False, True]
    assert p.st["ST"] == NO_ST_FOUND
    assert p.completed is True
    assert result["ST"] == [NO_ST_FOUND]


@pytest.mark.asyncio
async def test_no_query_before_threshold(
    mock_params, mock_processor_class, monkeypatch
):
    """Polishing can happen without querying: before the depth threshold is
    reached (query_event not set) no query is issued, whatever the number of
    polishing steps."""
    manager = _manager_for(mock_params, mock_processor_class, ["BC01"])
    p = manager.processors[0]

    calls = []

    async def mock_fetch(params_, bc, is_final_attempt=False):
        calls.append((bc, is_final_attempt))
        return {"Isolate": bc, "ST": "69", "final_timepoint": None}

    monkeypatch.setattr(manager, "fetch_consensus_for_sample", mock_fetch)

    sleep_count = {"n": 0}

    async def fake_sleep(seconds):
        sleep_count["n"] += 1
        for proc in manager.processors:
            proc.polish_iterations += 1
        # The depth threshold is only reached after a couple of polishing steps.
        if sleep_count["n"] >= 2:
            for proc in manager.processors:
                proc.query_event.set()

    monkeypatch.setattr("src.doras_manager.asyncio.sleep", fake_sleep)

    result = await manager.fetch_consensus_data_new()

    # Exactly one query, issued only after the threshold was reached (which
    # followed several polishing steps).
    assert len(calls) == 1
    assert p.polish_iterations >= 2
    assert p.st["ST"] == "69"
    assert result["ST"] == ["69"]


@pytest.mark.asyncio
async def test_mixed_batch_terminates_known_and_novel(
    mock_params, mock_processor_class, monkeypatch
):
    """Regression test for the original infinite hang on novel STs.

    A batch with one known-ST barcode and one novel barcode must terminate:
    the known barcode is solved on its first query, the novel barcode is
    retried MAX_QUERY_ATTEMPTS times (once per polishing step) and then marked
    NO_ST_FOUND, so every processor ends up completed and the query loop
    returns instead of looping forever.
    """
    manager = _manager_for(mock_params, mock_processor_class, ["BC01", "BC02"])
    for p in manager.processors:
        p.query_event.set()

    calls = {}

    async def mock_fetch(params_, bc, is_final_attempt=False):
        calls[bc] = calls.get(bc, 0) + 1
        if bc == "BC01":
            return {"Isolate": bc, "ST": "69", "final_timepoint": None}
        if is_final_attempt:
            return {"Isolate": bc, "ST": NO_ST_FOUND, "final_timepoint": None}
        return {"Isolate": bc, "ST": UNKNOWN_ST, "final_timepoint": None}

    monkeypatch.setattr(manager, "fetch_consensus_for_sample", mock_fetch)

    async def fake_sleep(seconds):
        for proc in manager.processors:
            if not proc.completed:
                proc.polish_iterations += 1

    monkeypatch.setattr("src.doras_manager.asyncio.sleep", fake_sleep)

    result = await manager.fetch_consensus_data_new()

    assert calls["BC01"] == 1  # known ST solved on the first query
    assert calls["BC02"] == MAX_QUERY_ATTEMPTS  # novel ST retried, then stopped
    st = dict(zip(result["Isolate"], result["ST"]))
    assert st["BC01"] == "69"
    assert st["BC02"] == NO_ST_FOUND
    assert all(p.completed for p in manager.processors)
