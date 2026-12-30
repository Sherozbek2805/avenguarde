"""Temperature guard for the graphics card (27 Dec 2026).
    import gpu_guard; gpu_guard.wait_cool()      # call between pieces of GPU work
When the card reaches ANALOG_GPU_MAX_C (default 80 C) the program sleeps until it is back at ANALOG_GPU_RESUME_C
(default 70 C), then goes on. The temperature is read with nvidia-smi, at most once every 3 seconds.
If the temperature cannot be read, the work is stopped (better no result than an unwatched card)."""
import os, subprocess, time
MAX_C = float(os.environ.get("ANALOG_GPU_MAX_C", 80)); RESUME_C = float(os.environ.get("ANALOG_GPU_RESUME_C", 70))
_last = [0.0]; stats = dict(pauses=0, seconds_paused=0.0, hottest=0.0)


def temperature():
    out = subprocess.run(["nvidia-smi", "--query-gpu=temperature.gpu", "--format=csv,noheader,nounits"], capture_output=True, text=True, timeout=20)
    return float(out.stdout.strip().splitlines()[0])


MIN_FREE_GB = float(os.environ.get("ANALOG_MIN_FREE_GB", 0.6)); RESUME_FREE_GB = float(os.environ.get("ANALOG_RESUME_FREE_GB", 1.0))


def free_ram_gb():
    """free physical memory of the computer in GB (Windows)"""
    import ctypes
    class M(ctypes.Structure):
        _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong)] + [(n, ctypes.c_ulonglong) for n in
                    ("ullTotalPhys", "ullAvailPhys", "ullTotalPageFile", "ullAvailPageFile", "ullTotalVirtual", "ullAvailVirtual", "ullAvailExtendedVirtual")]
    m = M(); m.dwLength = ctypes.sizeof(M); ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m)); return m.ullAvailPhys / 2 ** 30


def wait_memory():
    """pause while the computer is almost out of memory, so the desktop does not freeze"""
    try: f = free_ram_gb()
    except Exception: return
    stats["lowest_free_gb"] = round(min(stats.get("lowest_free_gb", 99.0), f), 2)
    if f >= MIN_FREE_GB: return
    t0 = time.time(); stats["memory_pauses"] = stats.get("memory_pauses", 0) + 1; print(f"only {f:.2f} GB of memory free: pausing until {RESUME_FREE_GB:.1f} GB", flush=True)
    while f < RESUME_FREE_GB and time.time() - t0 < 600:
        time.sleep(10); f = free_ram_gb()
    print(f"{f:.2f} GB free after {time.time()-t0:.0f} s: going on", flush=True)


_STOP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "cube", "_work", "PIPELINE_STOP")


def on_battery():
    """True when the charger is not connected (Windows); False when it is, or when it cannot be told"""
    import ctypes
    class S(ctypes.Structure):
        _fields_ = [("ACLineStatus", ctypes.c_ubyte), ("BatteryFlag", ctypes.c_ubyte), ("BatteryLifePercent", ctypes.c_ubyte), ("SystemStatusFlag", ctypes.c_ubyte),
                    ("BatteryLifeTime", ctypes.c_ulong), ("BatteryFullLifeTime", ctypes.c_ulong)]
    st = S()
    return bool(ctypes.windll.kernel32.GetSystemPowerStatus(ctypes.byref(st))) and st.ACLineStatus == 0


def wait_power():
    """pause while the laptop runs on its battery (a blackout), so the GPU does not drain it; go on when the charger is back"""
    try:
        if not on_battery(): return
    except Exception: return
    t0 = time.time(); stats["battery_pauses"] = stats.get("battery_pauses", 0) + 1; print("on battery: pausing until the charger is back", flush=True)
    while on_battery() and not os.path.exists(_STOP): time.sleep(15)
    stats["seconds_on_battery"] = stats.get("seconds_on_battery", 0.0) + time.time() - t0; print(f"power back after {time.time()-t0:.0f} s: going on", flush=True)


def wait_cool(force=False):
    if not force and time.time() - _last[0] < 3.0: return
    _last[0] = time.time(); wait_power()
    try: t = temperature()
    except Exception as e: raise RuntimeError(f"cannot read the GPU temperature ({type(e).__name__}); stopped to be safe")
    stats["hottest"] = max(stats["hottest"], t)
    if t < MAX_C: return
    t0 = time.time(); stats["pauses"] += 1; print(f"GPU at {t:.0f} C: pausing until {RESUME_C:.0f} C", flush=True)
    while t > RESUME_C:
        time.sleep(10); t = temperature()
    stats["seconds_paused"] += time.time() - t0; _last[0] = time.time(); print(f"GPU back at {t:.0f} C after {time.time()-t0:.0f} s: going on", flush=True)
