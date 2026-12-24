# -*- coding: utf-8 -*-
"""
Created on Wed Jul 30 13:46:26 2025

@author: au799106
"""
"""
Sentinel-2 E-Waste Monitoring Pipeline (Fully Integrated)
Includes:
- Cloud masking (skip > 40%)
- GeoTIFF outputs (normalized indices + bands)
- Time-series extraction per site/band/pixel
- STL decomposition (trend extraction)
- Geo-coded CSV export (raw + trend)
- Trend-based binary labeling (e-waste growth)
"""

# ========== IMPORTS ==========
import os
import re
import glob
import numpy as np
import pandas as pd
from datetime import datetime, timedelta
import matplotlib.pyplot as plt
from tqdm import tqdm
from sentinelhub import SHConfig, BBox, CRS, SentinelHubRequest, DataCollection, MimeType, bbox_to_dimensions
from statsmodels.tsa.seasonal import STL
import rasterio
from rasterio.transform import from_bounds
from rasterio.transform import xy
import xlsxwriter

# ========== CONFIG ==========
config = SHConfig()
config.instance_id = '3f5a4ce0-36fc-4f18-90a0-0bdbae8f4ad9'
config.sh_client_id = '6221373f-28ee-4e4b-90e2-2158fa1d6c5b'
config.sh_client_secret = '2GA1E16UW7ldqmWbjLbMqB2UQJrBVhsQ'

# ========== PATHS & CONSTANTS ==========
excel_path = "C:/Users/au799106/OneDrive - Aarhus universitet/Documents/ST_Ewaste_AI/00_Dataset/Known e-waste sites.xlsx"
OUT_DIR = "C:/Users/au799106/OneDrive - Aarhus universitet/Documents/ST_Ewaste_AI/00_Dataset/Sentinel2_2507"
BUFFER = 2  # km
RESOLUTION = 10  # m
START_DATE = "2017-01-01"
END_DATE = "2025-12-31"

BANDS = ["ndvi", "ndwi", "ndmi", "bsi", "nbr", "classification", "optimized"]
for b in BANDS:
    os.makedirs(os.path.join(OUT_DIR, b), exist_ok=True)

def dms_to_decimal(dms_str):
    dms_str = dms_str.strip().replace("’", "'").replace("”", "\"").replace("″", "\"").replace("º", "°")
    pattern = r"(\d+)\s*[°º]\s*(\d+)'\s*(\d+(?:\.\d+)?)\"?\s*([NSEW])"
    match = re.match(pattern, dms_str)
    if not match:
        raise ValueError(f"Invalid DMS format: {dms_str}")
    degrees, minutes, seconds, direction = match.groups()
    decimal = float(degrees) + float(minutes)/60 + float(seconds)/3600
    return -decimal if direction in ['S', 'W'] else decimal

def apply_dms_conversion(df):
    df.loc[:, 'Lat_dd'] = df['Latitude'].apply(dms_to_decimal)
    df.loc[:, 'Lon_dd'] = df['Longitude'].apply(dms_to_decimal)
    return df

def load_and_clean_excel(file_path):
    df = pd.read_excel(file_path, skiprows=1)
    df.columns = df.columns.str.strip().str.replace('\n', ' ').str.replace(r'\s+', ' ', regex=True)

    def find_col(name_hint):
        return next((col for col in df.columns if name_hint.lower() in col.lower()), None)

    col_coverage = find_col("EMIT coverage")
    col_visible = find_col("Visible site")
    col_category = find_col("Dumpsite category")

    if not all([col_coverage, col_visible, col_category]):
        raise ValueError("Missing required columns")

    df_orange = df[
        (df[col_coverage].astype(str).str.strip().str.lower() == 'yes') |
        (df[col_visible].astype(str).str.strip().str.lower() == 'yes') |
        (df[col_category].astype(str).str.strip().isin(['Dumpsite', 'Scrapyard', 'Unstable dumpsite']))
    ]

    return apply_dms_conversion(df_orange)

def extract_sites_coordinates(input_file_path, buffer_km=BUFFER):
    df = load_and_clean_excel(input_file_path)
    site_tables = {}
    buffer_deg = buffer_km / 111.0

    for i, row in df.iterrows():
        name, lat, lon, country = row['Name'], row['Lat_dd'], row['Lon_dd'], row.get('Country', 'Unknown')
        lat_min = round(lat - buffer_deg / 2, 6)
        lat_max = round(lat + buffer_deg / 2, 6)
        lon_min = round(lon - buffer_deg / 2, 6)
        lon_max = round(lon + buffer_deg / 2, 6)
        key = f"{name.strip().replace(' ', '_')}_{country.strip().upper()}"
        site_tables[key] = [lat_min, lon_min, lat_max, lon_max]

    return site_tables

def generate_time_intervals(start_date, end_date, step_days=6):
    start = datetime.strptime(start_date, "%Y-%m-%d")
    end = datetime.strptime(end_date, "%Y-%m-%d")
    intervals = []
    while start < end:
        stop = start + timedelta(days=step_days)
        intervals.append((start.strftime("%Y-%m-%d"), stop.strftime("%Y-%m-%d")))
        start = stop
    return intervals

EVALSCRIPTS = {
    # === NDVI ===
    "ndvi": """//VERSION=3
function setup() {
    return { input: ["B04", "B08"], output: { bands: 1, sampleType: "FLOAT32" } };
}
function evaluatePixel(samples) {
    return [index(samples.B08, samples.B04)];
}""",
# === NDWI ===
    "ndwi": """//VERSION=3
function setup() {
    return { input: ["B03", "B08"], output: { bands: 1, sampleType: "FLOAT32" } };
}
function evaluatePixel(samples) {
    return [index(samples.B03, samples.B08)];
}""",
 # === NDMI ===
    "ndmi": """//VERSION=3
function setup() {
    return { input: ["B11", "B8A"], output: { bands: 1, sampleType: "FLOAT32" } };
}
function evaluatePixel(samples) {
    return [index(samples.B8A, samples.B11)];
}""",
# === BSI (Bare Soil Index) ===
    "bsi": """//VERSION=3
function setup() {
    return { input: ["B02", "B04", "B08", "B11"], output: { bands: 1, sampleType: "FLOAT32" } };
}
function evaluatePixel(s) {
    let num = (s.B11 + s.B04) - (s.B08 + s.B02);
    let denom = (s.B11 + s.B04) + (s.B08 + s.B02);
    return [2.5 * (num / denom)];
}""",
 # === NBR ===
    "nbr": """//VERSION=3
function setup() {
    return { input: ["B08", "B12"], output: { bands: 1, sampleType: "FLOAT32" } };
}
function evaluatePixel(samples) {
    return [index(samples.B08, samples.B12)];
}""",
# === Land Classification Color Map ===

    "classification": """//VERSION=3
function RGBToColor(r, g, b, dataMask) {
    return [r / 255, g / 255, b / 255, dataMask];
}
function setup() {
    return { input: ["SCL", "dataMask"], output: { bands: 4 } };
}
function evaluatePixel(samples) {
    switch (samples.SCL) {
        case 0: return RGBToColor(0, 0, 0, samples.dataMask);
        case 1: return RGBToColor(255, 0, 0, samples.dataMask);
        case 2: return RGBToColor(47, 47, 47, samples.dataMask);
        case 3: return RGBToColor(100, 50, 0, samples.dataMask);
        case 4: return RGBToColor(0, 160, 0, samples.dataMask);
        case 5: return RGBToColor(255, 230, 90, samples.dataMask);
        case 6: return RGBToColor(0, 0, 255, samples.dataMask);
        case 7: return RGBToColor(128, 128, 128, samples.dataMask);
        case 8: return RGBToColor(192, 192, 192, samples.dataMask);
        case 9: return RGBToColor(255, 255, 255, samples.dataMask);
        case 10: return RGBToColor(100, 200, 255, samples.dataMask);
        case 11: return RGBToColor(255, 150, 255, samples.dataMask);
        default: return RGBToColor(0, 0, 0, samples.dataMask);
    }
}""",
# === Optimized RGB Stretch ===
    "optimized": """//VERSION=3
function setup() {
    return { input: ["B04", "B03", "B02", "dataMask"], output: { bands: 4 } };
}
function evaluatePixel(samples) {
    function stretch(val) {
        return val > 0.15 ? Math.cbrt(0.6 * val) : 2.9876 * val;
    }
    return [
        stretch(samples.B04),
        stretch(samples.B03),
        stretch(samples.B02),
        samples.dataMask
    ];
}""",

}


# === SITE COORDINATES ===
SITES = extract_sites_coordinates(excel_path)

# ========== DOWNLOAD AND PROCESS DATA ==========

def download_data(site_name, bbox_coords):
    bbox = BBox(bbox=bbox_coords, crs=CRS.WGS84)
    size = bbox_to_dimensions(bbox, RESOLUTION)
    intervals = generate_time_intervals(START_DATE, END_DATE)

    for interval in intervals:
        date_str = interval[0]

        # Check if all band files exist for this date — if so, skip entire interval
        if all(os.path.exists(os.path.join(OUT_DIR, band, f"{site_name}_{band}_{date_str}.tif")) for band in EVALSCRIPTS):
            continue

        # Cloud mask check
        cloud_evalscript = """//VERSION=3
        function setup() {
            return {
                input: ["CLM"],
                output: { bands: 1 }
            };
        }
        function evaluatePixel(s) {
            return [s.CLM];
        }"""

        clm_req = SentinelHubRequest(
            evalscript=cloud_evalscript,
            input_data=[SentinelHubRequest.input_data(
                data_collection=DataCollection.SENTINEL2_L2A,
                time_interval=interval
            )],
            responses=[SentinelHubRequest.output_response("default", MimeType.TIFF)],
            bbox=bbox,
            size=size,
            config=config
        )

        try:
            cloud = clm_req.get_data()[0].squeeze()
            if np.mean(cloud) > 0.4:
                continue
        except Exception:
            continue

        # Download and save each band
        for band, script in EVALSCRIPTS.items():
            out_path = os.path.join(OUT_DIR, band, f"{site_name}_{band}_{date_str}.tif")

            # Skip if already downloaded
            if os.path.exists(out_path):
                continue

            req = SentinelHubRequest(
                evalscript=script,
                input_data=[SentinelHubRequest.input_data(
                    data_collection=DataCollection.SENTINEL2_L2A,
                    time_interval=interval
                )],
                responses=[SentinelHubRequest.output_response("default", MimeType.TIFF)],
                bbox=bbox,
                size=size,
                config=config
            )

            try:
                data = req.get_data()[0].squeeze()
            except Exception:
                continue

            # Normalize
            if band in ["ndvi", "ndwi", "ndmi", "bsi", "nbr"]:
                data = (np.clip(data, -1, 1) + 1) / 2
            else:
                data = np.clip(data, 0, 1)

            # Save GeoTIFF
            transform = from_bounds(*bbox_coords, data.shape[1], data.shape[0])
            profile = {
                'driver': 'GTiff',
                'height': data.shape[0],
                'width': data.shape[1],
                'count': data.shape[2] if data.ndim == 3 else 1,
                'dtype': 'float32',
                'crs': 'EPSG:4326',
                'transform': transform
            }

            os.makedirs(os.path.dirname(out_path), exist_ok=True)
            with rasterio.open(out_path, 'w', **profile) as dst:
                if data.ndim == 3:
                    for i in range(data.shape[2]):
                        dst.write(data[:, :, i], i + 1)
                else:
                    dst.write(data, 1)




# === TIME SERIES PROCESSING ===
def extract_pixel_time_series(site_name, band):
    files = sorted(glob.glob(os.path.join(OUT_DIR, band, f"{site_name}_{band}_*.tif")))
    ts = []
    dates = []
    for f in files:
        with rasterio.open(f) as src:
            arr = src.read(1).astype(np.float32)
            ts.append(arr)
            dates.append(datetime.strptime(re.search(r"(\d{4}-\d{2}-\d{2})", f).group(1), "%Y-%m-%d"))
            transform = src.transform
            rows, cols = arr.shape
    return np.stack(ts), dates, rows, cols, transform

def decompose_time_series(ts):
    trends = []
    seasonals = []
    for px in ts.reshape(ts.shape[0], -1).T:
        if np.all(np.isnan(px)):
            trends.append(np.full_like(px, np.nan))
            seasonals.append(np.full_like(px, np.nan))
            continue
        try:
            result = STL(px, period=12, robust=True).fit()
            trends.append(result.trend)
            seasonals.append(result.seasonal)
        except:
            trends.append(np.full_like(px, np.nan))
            seasonals.append(np.full_like(px, np.nan))
    return (
        np.array(trends).T.reshape(ts.shape),
        np.array(seasonals).T.reshape(ts.shape),
    )

def save_time_series(site, band, ts_array, trend_array, seasonal_array, dates, rows, cols, transform):
    import pandas as pd
    from rasterio.transform import xy

    base_path = os.path.join(OUT_DIR, "time_series", band, site)
    os.makedirs(base_path, exist_ok=True)

    lat_list = []
    lon_list = []
    raw_data = []
    trend_data = []
    seasonal_data = []

    for row in range(rows):
        for col in range(cols):
            ts = ts_array[:, row, col]
            trend = trend_array[:, row, col]
            seasonal = seasonal_array[:, row, col]
            if np.all(np.isnan(ts)):
                continue
            lon, lat = xy(transform, row, col, offset='center')
            lat_list.append(lat)
            lon_list.append(lon)
            raw_data.append(ts)
            trend_data.append(trend)
            seasonal_data.append(seasonal)

    date_columns = [date.strftime("%Y-%m-%d") for date in dates]
    def make_df(data_matrix):
        df = pd.DataFrame(data_matrix, columns=date_columns)
        df.insert(0, "longitude", lon_list)
        df.insert(0, "latitude", lat_list)
        return df

    make_df(raw_data).to_excel(os.path.join(base_path, "raw_values.xlsx"), index=False)
    make_df(trend_data).to_excel(os.path.join(base_path, "trend_values.xlsx"), index=False)
    make_df(seasonal_data).to_excel(os.path.join(base_path, "seasonal_values.xlsx"), index=False)

def label_sites(site, band, trend, rows, cols, transform):
    labels = np.zeros((rows, cols), dtype=np.uint8)
    for row in range(rows):
        for col in range(cols):
            ts = trend[:, row, col]
            if np.all(np.isnan(ts)):
                continue
            if ts[-1] - ts[0] > 0.05:
                labels[row, col] = 1

    # Save label GeoTIFF
    tif_path = os.path.join(OUT_DIR, "labels", f"{site}_{band}_labels.tif")
    os.makedirs(os.path.dirname(tif_path), exist_ok=True)
    with rasterio.open(tif_path, 'w', driver='GTiff', height=rows, width=cols, count=1, dtype='uint8', crs='EPSG:4326', transform=transform) as dst:
        dst.write(labels, 1)

    # Save tabular labels
    label_path = os.path.join(OUT_DIR, "labels", f"{site}_labels.xlsx")
    

    records = []
    for row in range(rows):
        for col in range(cols):
            lon, lat = xy(transform, row, col, offset='center')
            records.append({"latitude": lat, "longitude": lon, "label": labels[row, col]})
    df = pd.DataFrame.from_records(records)

    with pd.ExcelWriter(label_path, engine="xlsxwriter", mode='a' if os.path.exists(label_path) else 'w') as writer:
        df.to_excel(writer, sheet_name=band, index=False)

# === RUN ALL ===
def run_pipeline():
    for site, bbox in SITES.items():
        print(f"\n📍 Processing site: {site}")
        download_data(site, bbox)
        for band in BANDS:
            print(f"   📊 Band: {band}")
            try:
                ts, dates, rows, cols, transform = extract_pixel_time_series(site, band)
                trend, seasonal = decompose_time_series(ts)
                save_time_series(site, band, ts, trend, seasonal, dates, rows, cols, transform)

                if band in ["ndvi", "bsi", "ndmi", "nbr"]:
                    label_sites(site, band, trend, rows, cols, transform)
            except Exception as e:
                print(f"    Error processing {band} at {site}: {e}")

if __name__ == "__main__":
    run_pipeline()

