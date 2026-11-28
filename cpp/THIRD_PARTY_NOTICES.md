# Third-party notices

This project has no third-party code dependencies.

* The FFT is written in-repo (`cpp/include/fft3d.hpp`), deterministic
  radix-2, no external code. (An earlier plan to vendor pocketfft was
  dropped: the upstream host could not be fetched from the build
  environment, and the in-repo transform removes the dependency
  entirely.)
* Q# runs on Microsoft's qdk / qsharp Python packages, installed by the
  user into a virtual environment (see `qsharp/host/`); no Microsoft
  code is vendored in this repository.
* The tensor-train study uses numpy (BSD-licensed), not vendored.
