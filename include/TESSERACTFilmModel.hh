#ifndef TESSERACTFilmModel_hh
#define TESSERACTFilmModel_hh 1

#include "globals.hh"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <string>

namespace TESSERACT {

enum class FilmModel { Explicit, Kaplan };

inline FilmModel ParseFilmModelFromEnvironment() {
  const char* raw = std::getenv("TESSERACT_FILM_MODEL");
  if (raw == nullptr) return FilmModel::Explicit;

  std::string value(raw);
  value.erase(0, value.find_first_not_of(" \t\r\n"));
  const auto last = value.find_last_not_of(" \t\r\n");
  value.erase(last == std::string::npos ? 0 : last + 1);
  std::transform(value.begin(), value.end(), value.begin(),
                 [](unsigned char c) { return std::tolower(c); });

  if (value.empty() || value == "explicit" || value == "transport") {
    return FilmModel::Explicit;
  }
  if (value == "kaplan") return FilmModel::Kaplan;

  G4cerr << "WARNING: unknown TESSERACT_FILM_MODEL='" << raw
         << "'. Using explicit film transport." << G4endl;
  return FilmModel::Explicit;
}

// Parsed once per process; shared by all translation units and threads.
inline FilmModel SelectedFilmModel() {
  static const FilmModel model = ParseFilmModelFromEnvironment();
  return model;
}

inline const char* FilmModelName(FilmModel model) {
  return model == FilmModel::Kaplan ? "kaplan" : "explicit";
}

}  // namespace TESSERACT

#endif