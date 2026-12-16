"""Run all exact checks in a single process. Python assertions must be enabled."""
if not __debug__:raise RuntimeError("Do not use the -O flag")
import division, minus, halfspin, zero, transfer, attraction, radial
division.calc()
minus.test()
halfspin.test()
zero.test()
transfer.test()
attraction.test()
radial.test()
print("All stated symbolic checks passed.")
