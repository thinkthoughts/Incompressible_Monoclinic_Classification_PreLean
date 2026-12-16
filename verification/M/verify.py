"""Run the exact checks from scratch with Python assertions enabled."""
if not __debug__:raise RuntimeError("Assertions must be enabled")
import audit
audit.verify()
import arcs, models, return_curve, afamily
arcs.verify()
models.verify()
return_curve.verify()
afamily.verify()
print("All stated symbolic checks passed.")
