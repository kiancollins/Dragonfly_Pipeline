import pandas as pd
__all__ = ["filter_objects"]
# Filtering out data before starting analyses




def filter_objects(df: pd.DataFrame, column: str, floor: float | int) -> pd.DataFrame:
    """ Drop objects with esd_um below the floor. Prints how many were removed. """

    kept = df[df[column] >= floor].copy()
    print(f"filter_objects: kept {len(kept)}/{len(df)} (dropped {len(df) - len(kept)} below {floor} µm)")
    return kept

