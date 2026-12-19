.onAttach <- function(libname, pkgname){

  packageStartupMessage(
    "Since version 2.5.0, zcurve includes several fixes and updates to the algorithm, so results can ",
    "differ from earlier versions.\n",
    "- See the changes: news(package = \"zcurve\")\n",
    "- To fully reproduce an earlier analysis, install the version it used, e.g.: ",
    "remotes::install_version(\"zcurve\", version = \"2.4.7\")"
  )
}
