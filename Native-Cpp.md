# Optional C++17 moments kernel
This is an isolated programming demonstration for in-memory inert-coordinate arrays only. It calculates the centroid and population covariance with two-pass extended-precision accumulation. It does not interpret biological function, topology or trajectories. The standalone notebook **does not require or call this component**.

On Linux with g++ and NumPy installed, run from the project root:

    python test_moments.py

The test compiles a local shared library, compares results with NumPy for 10 deterministic synthetic 2D/3D arrays (1 to 100,000 points), rejects a non-finite value and measures local median invocation times. No performance guarantee or biological validation is implied. Other platforms may need different shared-library compiler flags.
