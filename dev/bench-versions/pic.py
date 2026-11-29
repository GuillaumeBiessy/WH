"""Peak memory of a running Windows process, read by GetProcessMemoryInfo.

    python pic.py <pid>   ->  "<peak commit bytes> <peak working set bytes> <current commit bytes>"

Peak commit (PeakPagefileUsage, private bytes) counts every allocation of the process, R heap,
C++ and BLAS buffers alike, and is not lowered when Windows trims the working set under memory
pressure; the working set peak is printed for reference only. Called by un_essai.R on its own pid.
"""
import ctypes
import sys
from ctypes import wintypes


class PMC(ctypes.Structure):
    _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD),
                ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
                ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t), ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t)]


def main() -> int:
    pid = int(sys.argv[1])
    k32 = ctypes.WinDLL("kernel32", use_last_error=True)
    k32.OpenProcess.restype = wintypes.HANDLE
    h = k32.OpenProcess(0x1000, False, pid)  # PROCESS_QUERY_LIMITED_INFORMATION
    if not h:
        print("ERR OpenProcess", ctypes.get_last_error())
        return 1
    pmc = PMC()
    pmc.cb = ctypes.sizeof(PMC)
    ok = k32.K32GetProcessMemoryInfo(h, ctypes.byref(pmc), pmc.cb)
    k32.CloseHandle(h)
    if not ok:
        print("ERR GetProcessMemoryInfo", ctypes.get_last_error())
        return 1
    print(pmc.PeakPagefileUsage, pmc.PeakWorkingSetSize, pmc.PagefileUsage)
    return 0


if __name__ == "__main__":
    sys.exit(main())
