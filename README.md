## Prerequisites
- CMake
- RTools

## Build Steps
1. Clone `libxlsxwriter` and `sundials` into `\src` folder. `CMakeLists.txt` needs to be present.
1. In R terminal, run `system("sh configure.win")` to call CMAke to build SUNDIALS library at `\src\sundials-install\`
1. Then run `devtools::build(binary = TRUE)` to compile `src/` into a .dll