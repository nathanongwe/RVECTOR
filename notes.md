### Creating files

#### 1. Create `src/practice.cpp`

This snippet demonstrates read-only R inputs (`cpp11::doubles`), allocating a new R vector (`cpp11::writable::doubles`), and exposing the function to R via `[[cpp11::register]]`.

```cpp
#include <cpp11.hpp>
using namespace cpp11;

[[cpp11::register]]
writable::doubles scale_and_shift_cpp(doubles x, double mult, double add) {
  R_xlen_t n = x.size();
  writable::doubles out(n);

  for (R_xlen_t i = 0; i < n; ++i) {
    out[i] = (x[i] * mult) + add;
  }

  return out;
}

```
#### 2. Create R Wrapper `R\wrappers.R`

Inside this R wrapper, check user inputs before passing them to C++, so invalid arguments produce clean R errors instead of crashing the R session.

```R
#' Scale and shift a numeric vector
#' @param x A numeric vector.
#' @param mult Multiplier.
#' @param add Value to add.
#' @export
scale_and_shift <- function(x, mult = 1, add = 0) {
  if (!is.numeric(x)) stop("`x` must be numeric.", call. = FALSE)
  scale_and_shift_cpp(as.double(x), as.double(mult), as.double(add))
}
```
---

### 2. Run the Workflow Loop in R

Open your R terminal in VS Code (`Ctrl+Shift+P` -> **R: Create R terminal**) and run these commands in order:

#### 1. **Scaffold the package** *(skip if your folder already has a `DESCRIPTION` file and `src/` folder)*:
```r
usethis::create_package(".")
usethis::use_cpp11()
```

#### 2a. **Generate R/C++ bindings:**
```r
cpp11::cpp_register()
```
Needs to be called when we change C++ function signatures or Roxygen tags

*What happens:* `cpp11` scans `src/` for `[[cpp11::register]]` tags and auto-generates `src/cpp11.cpp` and `R/cpp11.R`. Never edit those two generated files manually.

#### 2b. **Update NAMESPACE**
```r
devtools::document()
```
Needs to be called we added/removed `#' @export` or edited `#'` docs in R code (wrapper).

*What happens:* Every `#'` documentation block above a function gets converted into an .Rd (R Documentation) file inside the `man/` folder.

#### 3. **Compile and load into memory:**
```r
devtools::load_all()
```


*What happens:* R invokes your C++ compiler to build the shared library (`.so` or `.dll`) and loads `scale_and_shift()` into your active R session.

#### 4. **Test the function:**
```r
scale_and_shift(c(1, 2, 3), mult = 2, add = 10)
# Expected output: [1] 12 14 16
```

#### 5. **Build the pre-compiled Windows binary**
```r
devtools::build(binary = TRUE)
```
R compiles `src/` into a `.dll`  and outputs `<package>_<version>.zip` in your parent directory.

### 6. Installing and Using the Built `.zip` Package

Once you distribute the `<package>_<version>.zip` file to Windows users, they can install and run it without Rtools, a C++ compiler, or the `cpp11` package.

#### 1. Start a Clean R Session

If the user already has an older version of your package loaded, Windows locks the active `.dll` file and blocks overwriting it. Have them restart R before installing:

* **VS Code / R Terminal:** Close and reopen the R terminal (or run `q()` and start a fresh `R` session).
* **RStudio:** Press `Ctrl+Shift+F10` (**Session > Restart R**).

#### 2. Install the Pre-Compiled Binary

Have the user run `install.packages()` pointing directly to the `.zip` file (do **not** manually unzip the file first):

```r
install.packages("C:/path/to/yourpackage_0.1.0.zip", repos = NULL, type = "win.binary")
```

*Tip:*
- *Users can also run `install.packages(file.choose(), repos = NULL, type = "win.binary")` to select the `.zip` file through a standard Windows file picker.*
- *Uninstall by running `remove.packages("yourpackage")`*


#### 3. Install Runtime Dependencies (If Any)

Because `cpp11` is header-only (`LinkingTo`), its code is already compiled inside your `.dll`—end users **do not** need `cpp11` installed. However, `repos = NULL` disables automatic CRAN dependency downloads, so if your `DESCRIPTION` file lists external packages under `Imports`, users must install those once from CRAN:

```r
# Only required if your package lists other R packages under Imports
install.packages(c("dplyr", "rlang"))
```

#### 4. Load and Run

Once installed, your package works like any standard CRAN package:

```r
library(yourpackage)
test::scale_and_shift(c(1, 2, 3), mult = 2, add = 10)
```

---

### Common Installation Issues & Fixes

| Symptom | Cause | Fix |
| --- | --- | --- |
| `cannot remove prior installation of package` | An open R session still has your package's `.dll` loaded in memory. | Close all R sessions/terminals, open a fresh session, and re-run `install.packages()`. |
| `package '...' was built under R version 4.x.y` | The user's R version differs from the R version that compiled the `.zip`. | Usually safe across patch versions (e.g., `4.4.1` vs `4.4.2`). If major/minor versions differ (`4.3` vs `4.4`), rebuild the binary on their R version or have them update R. |
| `Error in library(...) : there is no package called '...'` | A runtime package listed in your `Imports` field is missing on the user's machine. | Have the user run `install.packages("<missing_pkg>")` from CRAN, then reload your package. |
| `'...' is not an exported object from 'namespace:...'` | The function lacked `#' @export` above its R wrapper or in `R/cpp11.R` when built. | Ensure your R wrapper exports the function, re-run `devtools::document()`, and rebuild the `.zip`. |