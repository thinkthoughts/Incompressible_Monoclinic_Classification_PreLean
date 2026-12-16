"""Regenerate the local symbolic calculations from the stress equations."""
if not __debug__: raise RuntimeError("Use Python with assertions enabled")
import cone, endpoint, positive
cone.family()
endpoint.verify()
positive.verify()
cone.verify()
print("All stated symbolic checks passed.")
