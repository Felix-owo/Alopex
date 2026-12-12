"""Alopex downstream analysis and plotting. Import functions from their respective modules."""

# Apply pandas' documented CSV missing-value spellings only to numerical measurements.
CSV_NUMERIC_NA = (
    "", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan",
    "1.#IND", "1.#QNAN", "<NA>", "N/A", "NA", "NULL", "NaN", "None", "n/a", "nan", "null",
)
