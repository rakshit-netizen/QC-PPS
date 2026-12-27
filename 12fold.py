import struct
import math
import numpy as np
from scipy.ndimage import minimum_filter

# ==========================================
# 1. PARAMETERS & DESIGN RULES (From Slides)
# ==========================================
GRID_NM = 1.0                 # 1 nm database unit (1e-9 m)
DEVICE_SIZE_UM = 20.0         # 20 x 20 um device window
FLOORPLAN_SIZE_UM = 80.0      # 80 x 80 um layout area
ALIGN_OFFSET_UM = 30.0        # Alignment marks at (+/-30, +/-30) um

# Mapping & Defect Parameters
W0_UM = 1.2                   # Gaussian defect waist (1.2 um)
R_MIN_BASE_NM = 50.0          # Base radius range: 50 nm to 85 nm
R_MAX_BASE_NM = 85.0
R_CUTOFF_NM = 35.0            # Process rule: drop holes < 35 nm radius
MIN_WALL_NM = 60.0            # Process rule: >= 60 nm silicon between holes

# GDSII Layer Map (Layer / Datatype)
LAYER_HOLE_ETCH = (2, 0)      # Holes etched through 220 nm Si
LAYER_ALIGN_MARK = (3, 0)     # Four cross marks
LAYER_DEVREC = (68, 0)        # 20 x 20 um device outline
LAYER_FLOORPLAN = (99, 0)     # 80 x 80 um floorplan outline


# ==========================================
# 2. 12-FOLD QUASICRYSTAL FIELD & REFINEMENT
# ==========================================
def quasicrystal_field(x, y, k=16.5):
    """
    12-fold symmetric quasicrystal interference pattern (6 plane waves).
    Low values correspond to air-hole sites.
    """
    val = np.zeros_like(x, dtype=np.float64)
    for m in range(6):
        theta = m * np.pi / 6.0
        val += np.cos(k * (x * np.cos(theta) + y * np.sin(theta)))
    return val / 6.0


def newton_refine_minimum(x0, y0, k=16.5, steps=5):
    """Refines a local minimum on the continuous field to < 1 nm precision."""
    x, y = float(x0), float(y0)
    angles = [m * np.pi / 6.0 for m in range(6)]
    cos_t = np.cos(angles)
    sin_t = np.sin(angles)

    for _ in range(steps):
        phase = k * (x * cos_t + y * sin_t)
        s = np.sin(phase)
        c = np.cos(phase)

        # Gradient
        gx = np.sum(-k * cos_t * s) / 6.0
        gy = np.sum(-k * sin_t * s) / 6.0

        # Hessian
        hxx = np.sum(-(k**2) * (cos_t**2) * c) / 6.0
        hyy = np.sum(-(k**2) * (sin_t**2) * c) / 6.0
        hxy = np.sum(-(k**2) * cos_t * sin_t * c) / 6.0

        det = hxx * hyy - hxy**2
        if abs(det) < 1e-12:
            break
        dx = -(hyy * gx - hxy * gy) / det
        dy = -(-hxy * gx + hxx * gy) / det
        x += dx
        y += dy
        if math.hypot(dx, dy) < 1e-4:  # < 0.1 nm
            break
    return x, y


def generate_hole_sites():
    """Finds index minima, applies Gaussian defect & process rules."""
    half = DEVICE_SIZE_UM / 2.0
    # Coarse grid (25 nm step) to locate all local minima
    coords = np.arange(-half + 0.15, half - 0.15, 0.025)
    X, Y = np.meshgrid(coords, coords)
    Z = quasicrystal_field(X, Y)

    # Detect local minima using 5x5 neighborhood filter
    local_min = (Z == minimum_filter(Z, size=5)) & (Z < -0.2)
    min_y, min_x = np.where(local_min)

    depths = -Z[min_y, min_x]
    d_min, d_max = depths.min(), depths.max()

    candidates = []
    for iy, ix in zip(min_y, min_x):
        rx, ry = newton_refine_minimum(X[iy, ix], Y[iy, ix])
        if abs(rx) > (half - 0.1) or abs(ry) > (half - 0.1):
            continue

        # 1. Depth sets base radius (50 nm to 85 nm)
        depth = -quasicrystal_field(np.array(rx), np.array(ry))
        norm_depth = np.clip((depth - d_min) / (d_max - d_min + 1e-12), 0.0, 1.0)
        r_base = R_MIN_BASE_NM + norm_depth * (R_MAX_BASE_NM - R_MIN_BASE_NM)

        # 2. Gaussian defect scaling: Radius * (1 - 0.8 * exp(-rho^2 / w0^2))
        rho2 = rx**2 + ry**2
        r_final = r_base * (1.0 - 0.8 * math.exp(-rho2 / (W0_UM**2)))

        # 3. Process rule: Drop holes below 35 nm radius
        if r_final < R_CUTOFF_NM:
            continue

        # Snap to 1 nm grid (in nm)
        cx_nm = int(round(rx * 1000.0))
        cy_nm = int(round(ry * 1000.0))
        r_nm = int(round(r_final))
        candidates.append((cx_nm, cy_nm, r_nm))

    # 4. Process rule: Enforce >= 60 nm silicon wall between holes
    accepted = []
    for cx, cy, r in candidates:
        valid = True
        for acx, acy, ar in accepted:
            dist = math.hypot(cx - acx, cy - acy)
            if (dist - (r + ar)) < MIN_WALL_NM:
                valid = False
                break
        if valid:
            accepted.append((cx, cy, r))

    return accepted


# ==========================================
# 3. CUSTOM BINARY GDSII WRITER & READER
# ==========================================
class CustomGDSIIWriter:
    """Standalone binary GDSII stream writer (no external GDS libraries)."""

    def __init__(self, cell_name="QCPPS_TOP"):
        self.cell_name = cell_name
        self.buf = bytearray()

    def _rec(self, rec_type, data_type, payload=b""):
        length = 4 + len(payload)
        self.buf.extend(struct.pack(">HBB", length, rec_type, data_type))
        self.buf.extend(payload)

    def _str_payload(self, s):
        b = s.encode("ascii")
        if len(b) % 2 == 1:
            b += b"\x00"
        return b

    def start_library(self, lib_name="QCPPS_LIB"):
        # HEADER (version 600)
        self._rec(0x00, 0x02, struct.pack(">h", 600))
        # BGNLIB (12 two-byte ints for timestamps)
        self._rec(0x01, 0x02, struct.pack(">12h", *([2026, 1, 1, 0, 0, 0] * 2)))
        # LIBNAME
        self._rec(0x02, 0x06, self._str_payload(lib_name))
        # UNITS: 1 user unit = 1 um (1e-6 m), 1 db unit = 1 nm (1e-9 m) -> 1e-3 user units
        self._rec(0x03, 0x05, self._float64_gds(1e-3) + self._float64_gds(1e-9))
        # BGNSTR
        self._rec(0x05, 0x02, struct.pack(">12h", *([2026, 1, 1, 0, 0, 0] * 2)))
        # STRNAME
        self._rec(0x06, 0x06, self._str_payload(self.cell_name))

    @staticmethod
    def _float64_gds(val):
        """Converts IEEE-754 float to 8-byte IBM/GDSII floating point."""
        if val == 0.0:
            return b"\x00" * 8
        sign = 0x80 if val < 0 else 0x00
        val = abs(val)
        exp = 64
        while val >= 1.0:
            val /= 16.0
            exp += 1
        while val < 1.0 / 16.0:
            val *= 16.0
            exp -= 1
        mantissa = int(val * (1 << 56))
        header = sign | (exp & 0x7F)
        return bytes([header]) + mantissa.to_bytes(7, "big")

    def add_polygon(self, points_nm, layer, datatype=0):
        """Writes a closed BOUNDARY element with integer nm coordinates."""
        if points_nm[0] != points_nm[-1]:
            points_nm = list(points_nm) + [points_nm[0]]
        self._rec(0x08, 0x00)                                    # BOUNDARY
        self._rec(0x0D, 0x02, struct.pack(">h", layer))          # LAYER
        self._rec(0x0E, 0x02, struct.pack(">h", datatype))       # DATATYPE
        xy_bytes = b"".join(struct.pack(">ii", int(x), int(y)) for x, y in points_nm)
        self._rec(0x10, 0x03, xy_bytes)                          # XY (32-bit ints)
        self._rec(0x11, 0x00)                                    # ENDEL

    def finish(self, filename):
        self._rec(0x07, 0x00)  # ENDSTR
        self._rec(0x04, 0x00)  # ENDLIB
        with open(filename, "wb") as f:
            f.write(self.buf)


def circle_polygon_nm(cx, cy, r, min_v=21, max_v=29):
    """Approximates circle with 21 to 29 vertices snapped to 1 nm grid."""
    # Scale vertex count smoothly between 21 and 29 based on radius
    t = np.clip((r - 35.0) / (85.0 - 35.0), 0.0, 1.0)
    n_verts = int(round(min_v + t * (max_v - min_v)))
    angles = np.linspace(0, 2 * np.pi, n_verts, endpoint=False)
    pts = [
        (int(round(cx + r * math.cos(a))), int(round(cy + r * math.sin(a))))
        for a in angles
    ]
    return pts


def box_polygon_nm(half_size_nm):
    s = int(half_size_nm)
    return [(-s, -s), (s, -s), (s, s), (-s, s)]


def cross_polygon_nm(cx, cy, arm_len=6000, arm_width=1000):
    """Generates a single non-overlapping 12-vertex cross alignment mark."""
    L, W = arm_len, arm_width // 2
    return [
        (cx - W, cy + L), (cx + W, cy + L),
        (cx + W, cy + W), (cx + L, cy + W),
        (cx + L, cy - W), (cx + W, cy - W),
        (cx + W, cy - L), (cx - W, cy - L),
        (cx - W, cy - W), (cx - L, cy - W),
        (cx - L, cy + W), (cx - W, cy + W),
    ]


# ==========================================
# 4. READ-BACK VERIFICATION CHECK
# ==========================================
def verify_gds_readback(filename):
    """Parses binary GDSII stream back to verify polygon & vertex counts."""
    with open(filename, "rb") as f:
        data = f.read()

    idx = 0
    poly_count = 0
    hole_vertex_counts = []
    current_layer = None

    while idx < len(data):
        rec_len, rec_type, _ = struct.unpack(">HBB", data[idx:idx + 4])
        payload = data[idx + 4:idx + rec_len]
        if rec_type == 0x0D:  # LAYER
            current_layer = struct.unpack(">h", payload)[0]
        elif rec_type == 0x10:  # XY
            num_pts = (len(payload) // 8) - 1  # Exclude closing duplicate point
            poly_count += 1
            if current_layer == LAYER_HOLE_ETCH[0]:
                hole_vertex_counts.append(num_pts)
        idx += rec_len

    print(f"Verified file: {filename} ({len(data)/1024:.1f} KB)")
    print(f"Total polygons: {poly_count} | Hole polygons: {len(hole_vertex_counts)}")
    if hole_vertex_counts:
        print(f"Vertices per hole: {min(hole_vertex_counts)} to {max(hole_vertex_counts)}")


# ==========================================
# 5. MAIN EXECUTION
# ==========================================
if __name__ == "__main__":
    output_gds = "QCPPS_TOP.gds"
    holes = generate_hole_sites()

    writer = CustomGDSIIWriter(cell_name="QCPPS_TOP")
    writer.start_library()

    # 1. Layer 2/0: Etched air holes
    for cx, cy, r in holes:
        verts = circle_polygon_nm(cx, cy, r, min_v=21, max_v=29)
        writer.add_polygon(verts, *LAYER_HOLE_ETCH)

    # 2. Layer 3/0: Four alignment marks at (+/-30, +/-30) um
    offset_nm = int(ALIGN_OFFSET_UM * 1000)
    for sx in (-1, 1):
        for sy in (-1, 1):
            writer.add_polygon(
                cross_polygon_nm(sx * offset_nm, sy * offset_nm),
                *LAYER_ALIGN_MARK
            )

    # 3. Layer 68/0: 20 x 20 um DEVREC window
    writer.add_polygon(box_polygon_nm(int((DEVICE_SIZE_UM / 2) * 1000)), *LAYER_DEVREC)

    # 4. Layer 99/0: 80 x 80 um FLOORPLAN boundary
    writer.add_polygon(box_polygon_nm(int((FLOORPLAN_SIZE_UM / 2) * 1000)), *LAYER_FLOORPLAN)

    writer.finish(output_gds)
    verify_gds_readback(output_gds)