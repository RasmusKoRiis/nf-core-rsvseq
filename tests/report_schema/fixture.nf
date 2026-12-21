// Only the report producer is synthetic. Exercise the shipping adapter and publish rules.
process REPORT {
    output:
    path 'RUN.csv', emit: report

    script:
    """
    cat > RUN.csv <<'CSV'
    Sample,RunID,Instrument ID,Date,Release Version,Site note
    00068,001,Device,2026-01-02,dev,"a,b"
    CSV
    """
}
