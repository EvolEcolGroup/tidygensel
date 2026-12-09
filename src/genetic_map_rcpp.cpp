/******************************************************************************/
// Reading genetic map files (read_genetic_map()).
//
// The genetic positions are converted with the C library's strtod(), which
// returns the nearest double to each number, as gensel (parse_double() in its
// src/util.cpp) and selscan do. R's own conversion (as.numeric(),
// read.table(), data.table::fread()) is not always correctly rounded: it
// converts through an 80-bit long double and then rounds to a double, and
// for numbers that fall almost halfway between two doubles this double
// rounding can return the farther one, which it does for about 0.03% of the
// positions of a map interpolated to 10 decimal places. (Under valgrind,
// which emulates long doubles with 53 bits, R reads them correctly.)
//
// R reads the bytes of the file (decompressing it if needed) with readBin(),
// and the lines are parsed here directly from that buffer, without a string
// per line: a map of a whole human chromosome has millions of lines.
/******************************************************************************/

#include <Rcpp.h>
#include <charconv>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <string>
#include <system_error>

using namespace Rcpp;

namespace {

// a field of a line: its first byte and its length
struct Field {
  const char* p;
  size_t n;
};

bool is_separator(char c) { return c == ' ' || c == '\t' || c == '\r'; }

// a decimal number, as gensel's parse_double(): only digits, signs, the
// decimal point and the exponent are accepted (strtod() alone would also
// accept hexadecimal numbers, "inf" and "nan"), the whole field must be
// converted, and the value must be finite
bool parse_decimal(const Field& f, double& x) {
  if (f.n == 0) return false;
  for (size_t k = 0; k < f.n; k++) {
    char c = f.p[k];
    if (!((c >= '0' && c <= '9') || c == '.' || c == '-' || c == '+' ||
          c == 'e' || c == 'E')) {
      return false;
    }
  }
  // strtod() needs a NUL-terminated string: copy the field (on the stack
  // unless it is unusually long)
  char buf[64];
  std::string long_field;
  const char* s = buf;
  if (f.n < sizeof(buf)) {
    std::memcpy(buf, f.p, f.n);
    buf[f.n] = '\0';
  } else {
    long_field.assign(f.p, f.n);
    s = long_field.c_str();
  }
  // R sets LC_NUMERIC to "C", so the decimal point of strtod() is "."
  char* end = nullptr;
  x = std::strtod(s, &end);
  if (end != s + f.n) return false;
  return std::isfinite(x);
}

// a physical position: a whole number from 0 to INT_MAX, since positions are
// integers in the loci table of a gen_tibble
bool parse_position(const Field& f, int& x) {
  const char* b = f.p;
  const char* e = f.p + f.n;
  // from_chars() does not accept a leading "+"
  if (b < e && *b == '+') b++;
  if (b == e) return false;
  long long v = 0;
  auto res = std::from_chars(b, e, v);
  if (res.ec != std::errc() || res.ptr != e) return false;
  if (v < 0 || v > INT_MAX) return false;
  x = static_cast<int>(v);
  return true;
}

} // namespace

// Parse a genetic map file (four columns: chromosome, name, genetic position
// in cM, physical position in bp), given its bytes. Empty lines and lines
// whose first field starts with "#" are skipped. `file` is only used in the
// error messages.
// [[Rcpp::export]]
List parse_genetic_map_cpp(RawVector bytes, std::string file) {
  const char* buf = reinterpret_cast<const char*>(RAW(bytes));
  const size_t size = static_cast<size_t>(Rf_xlength(bytes));
  // the number of lines is at most the number of newlines plus one
  R_xlen_t max_lines = 1;
  for (size_t k = 0; k < size; k++) {
    if (buf[k] == '\n') max_lines++;
  }
  CharacterVector chromosome(max_lines), name(max_lines);
  NumericVector genetic_dist(max_lines);
  IntegerVector position(max_lines);
  // consecutive loci are usually on the same chromosome: reuse its string
  SEXP last_chrom = R_NilValue;
  const char* last_chrom_p = nullptr;
  size_t last_chrom_n = 0;
  R_xlen_t n_loci = 0;
  double line_no = 0;
  size_t i = 0;
  while (i < size) {
    // the line runs from i to the next newline (or the end of the buffer)
    const char* nl =
        static_cast<const char*>(std::memchr(buf + i, '\n', size - i));
    size_t end = nl ? static_cast<size_t>(nl - buf) : size;
    // line numbers count from 1, as in an editor
    line_no++;
    // split the line into fields at spaces and tabs (and the carriage
    // return of a file with CRLF line endings), keeping up to 5 fields to
    // tell 4 from more
    Field f[5] = {};
    int n_fields = 0;
    size_t j = i;
    while (j < end) {
      while (j < end && is_separator(buf[j])) j++;
      size_t k = j;
      while (k < end && !is_separator(buf[k])) k++;
      if (k > j) {
        if (n_fields < 5) f[n_fields] = Field{buf + j, k - j};
        n_fields++;
      }
      j = k;
    }
    i = end + 1;
    // empty lines and comments
    if (n_fields == 0 || f[0].p[0] == '#') continue;
    if (n_fields != 4) {
      stop("%s, line %.0f: expected 4 columns (chromosome, name, genetic "
           "position in cM, physical position in bp), found %d",
           file, line_no, n_fields);
    }
    double g;
    if (!parse_decimal(f[2], g)) {
      stop("%s, line %.0f: invalid genetic position '%s'", file, line_no,
           std::string(f[2].p, f[2].n));
    }
    int p;
    if (!parse_position(f[3], p)) {
      stop("%s, line %.0f: invalid physical position '%s' (expected a whole "
           "number from 0 to %d)",
           file, line_no, std::string(f[3].p, f[3].n), INT_MAX);
    }
    // the chromosome, as the previous one if it has the same name (the
    // character vector protects the string)
    if (last_chrom_p == nullptr || f[0].n != last_chrom_n ||
        std::memcmp(f[0].p, last_chrom_p, f[0].n) != 0) {
      last_chrom = Rf_mkCharLenCE(f[0].p, static_cast<int>(f[0].n),
                                  CE_NATIVE);
      last_chrom_p = f[0].p;
      last_chrom_n = f[0].n;
    }
    SET_STRING_ELT(chromosome, n_loci, last_chrom);
    SET_STRING_ELT(name, n_loci,
                   Rf_mkCharLenCE(f[1].p, static_cast<int>(f[1].n),
                                  CE_NATIVE));
    genetic_dist[n_loci] = g;
    position[n_loci] = p;
    n_loci++;
  }
  // drop the rows left unused (comments, empty lines, the last newline)
  if (n_loci == 0) {
    return List::create(_["chromosome"] = CharacterVector(0),
                        _["name"] = CharacterVector(0),
                        _["genetic_dist"] = NumericVector(0),
                        _["position"] = IntegerVector(0));
  }
  Range keep(0, n_loci - 1);
  return List::create(_["chromosome"] = chromosome[keep],
                      _["name"] = name[keep],
                      _["genetic_dist"] = genetic_dist[keep],
                      _["position"] = position[keep]);
}
