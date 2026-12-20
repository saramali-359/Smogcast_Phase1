import csv
import json
import math
import random
import os

# ---------------------------------------
# Configuration
# ---------------------------------------

ROWS = 256
COLS = 256
HOURS = 48
SEED = 42

OUTPUT_DIR = "SmogCast_Dataset_256"

random.seed(SEED)
os.makedirs(OUTPUT_DIR, exist_ok=True)


# ---------------------------------------
# Gaussian hotspot function
# ---------------------------------------

def gaussian(x, y, center_x, center_y, spread):
    distance = (
        (x - center_x) ** 2 +
        (y - center_y) ** 2
    )

    return math.exp(-distance / (2 * spread ** 2))


# ---------------------------------------
# Generate initial PM2.5 grid
# ---------------------------------------

initial_file = os.path.join(
    OUTPUT_DIR, "initial_conditions.csv"
)

# Several synthetic pollution hotspots
hotspots = [
    (15, 18, 90, 7),
    (45, 20, 75, 9),
    (30, 48, 110, 8),
    (52, 50, 65, 6)
]

initial_grid = []

with open(initial_file, "w", newline="") as file:

    writer = csv.writer(file)

    writer.writerow([
        "row",
        "col",
        "pm25_ug_m3"
    ])

    for i in range(ROWS):

        grid_row = []

        for j in range(COLS):

            # Background pollution
            pm25 = 35.0

            # Spatial variation
            pm25 += 8 * math.sin(i / 10)
            pm25 += 6 * math.cos(j / 12)

            # Add pollution hotspots
            for hx, hy, intensity, spread in hotspots:

                pm25 += intensity * gaussian(
                    i, j, hx, hy, spread
                )

            # Small random variation
            pm25 += random.uniform(-2, 2)

            # Keep concentration within a valid range
            pm25 = max(5.0, pm25)

            grid_row.append(pm25)

            writer.writerow([
                i,
                j,
                round(pm25, 3)
            ])

        initial_grid.append(grid_row)


# ---------------------------------------
# Generate hourly environmental inputs
# ---------------------------------------

forcing_file = os.path.join(
    OUTPUT_DIR, "hourly_forcing.csv"
)

with open(forcing_file, "w", newline="") as file:

    writer = csv.writer(file)

    writer.writerow([
        "hour",
        "row",
        "col",
        "emission_ug_m3_h",
        "wind_u_m_s",
        "wind_v_m_s",
        "temperature_c",
        "relative_humidity_pct"
    ])

    for hour in range(HOURS):

        # Daily temperature cycle
        temperature = (
            27
            + 7 * math.sin(
                2 * math.pi * (hour - 8) / 24
            )
        )

        # Humidity generally varies opposite to temperature
        humidity = (
            60
            - 15 * math.sin(
                2 * math.pi * (hour - 8) / 24
            )
        )

        # Emission activity: higher during morning/evening
        traffic_factor = (
            0.5
            + 0.8 * math.exp(
                -((hour - 8) ** 2) / 12
            )
            + 0.9 * math.exp(
                -((hour - 18) ** 2) / 15
            )
        )

        for i in range(ROWS):

            for j in range(COLS):

                # Spatial emission hotspots
                emission = 2.0

                emission += 8 * gaussian(
                    i, j, 15, 18, 8
                )

                emission += 7 * gaussian(
                    i, j, 45, 20, 10
                )

                emission += 9 * gaussian(
                    i, j, 30, 48, 9
                )

                emission *= traffic_factor

                emission += random.uniform(0, 0.5)

                # Wind components
                wind_u = (
                    2.5
                    + 0.5 * math.sin(hour / 6)
                    + random.uniform(-0.2, 0.2)
                )

                wind_v = (
                    1.0
                    + 0.4 * math.cos(hour / 8)
                    + random.uniform(-0.2, 0.2)
                )

                # Small spatial wind variation
                wind_u += 0.2 * math.sin(i / 10)
                wind_v += 0.2 * math.cos(j / 10)

                writer.writerow([
                    hour,
                    i,
                    j,
                    round(emission, 3),
                    round(wind_u, 3),
                    round(wind_v, 3),
                    round(temperature, 2),
                    round(humidity, 2)
                ])


# ---------------------------------------
# Save dataset metadata
# ---------------------------------------

metadata = {
    "project": "SmogCast",
    "dataset_type": "Synthetic",
    "location_reference": "Lahore-inspired grid",
    "rows": ROWS,
    "columns": COLS,
    "simulation_hours": HOURS,
    "time_step_hours": 1,
    "random_seed": SEED,
    "initial_conditions": {
        "file": "initial_conditions.csv",
        "variable": "PM2.5",
        "unit": "micrograms_per_cubic_meter"
    },
    "hourly_inputs": {
        "file": "hourly_forcing.csv",
        "emission_unit": "micrograms_per_cubic_meter_per_hour",
        "wind_unit": "meters_per_second",
        "temperature_unit": "degrees_Celsius",
        "humidity_unit": "percent"
    }
}

metadata_file = os.path.join(
    OUTPUT_DIR, "metadata.json"
)

with open(metadata_file, "w") as file:

    json.dump(metadata, file, indent=4)


# ---------------------------------------
# Completion message
# ---------------------------------------

print("SmogCast dataset generated successfully!")

print("Grid size:", ROWS, "x", COLS)
print("Total cells:", ROWS * COLS)
print("Forecast duration:", HOURS, "hours")

print("Output directory:", OUTPUT_DIR)
print("Files generated:")
print("- initial_conditions.csv")
print("- hourly_forcing.csv")
print("- metadata.json")

