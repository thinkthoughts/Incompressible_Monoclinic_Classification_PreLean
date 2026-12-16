"""Run with Python 3 and SymPy, assertions enabled."""
import derive as ds, motion, compare
if not __debug__:raise RuntimeError("Enable assertions")
ds.verify()
rows=ds.master()
V,eq,oh,og=motion.run(rows)
compare.verify(V,rows)
import curve
print("All stated symbolic checks passed.")
