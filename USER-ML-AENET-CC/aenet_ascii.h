#ifndef AENET_ASCII_H
#define AENET_ASCII_H

// Reader for ASCII (text) aenet ANN potential files.
//
// Two layouts are supported:
//
//  FMT_ASCII_PYTORCH : files written by nnASCII2bin.f90 (--to-ascii) of
//                      aenet-PyTorch (https://github.com/atomisticnet/aenet-PyTorch,
//                      tools/nnASCII2bin.f90) and by the aenet-PyTorch training
//                      code.  Fortran list-directed records: every array on one
//                      record, sfenv(2,nsf).
//
//  FMT_ASCII_AENET   : aenet standard ASCII layout, i.e. save_Network_ASCII +
//                      save_Setup_ASCII + save_TrnSet_info_ASCII of aenet:
//                      arrays written 4 per line ('(4(1x,ES24.17))',
//                      '(4(1x,I17))'), element names one per line, and
//                      sfenv(1:nenv,nsf).
//
// The two layouts differ structurally only in the length of the sfenv record
// (2*nsf vs nenv*nsf), but array wrapping and name lists are also handled
// differently, so the layout is detected from the first line of the weight
// record W (exactly 4 values -> aenet standard) unless it is given explicitly.
//
// The reader follows Fortran list-directed input rules where it matters:
// records may continue over several lines, values may be separated by blanks
// or commas, repeat counts "r*c" are expanded, and D exponents or exponents
// without the letter E (e.g. 1.0-100) are accepted.
//
// Works with C++11 and later.

#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <cstdlib>
#include <cmath>
#include <cctype>

namespace AENET_ASCII {

enum { FMT_AUTO = 0, FMT_BINARY = 1, FMT_ASCII = 2, FMT_ASCII_PYTORCH = 3, FMT_ASCII_AENET = 4 };

inline const char *format_name(int f){
  switch (f) {
  case FMT_BINARY:        return "binary";
  case FMT_ASCII:         return "ascii";
  case FMT_ASCII_PYTORCH: return "ascii (aenet-PyTorch / nnASCII2bin)";
  case FMT_ASCII_AENET:   return "ascii (aenet standard)";
  default:                return "auto";
  }
}

// contents of an aenet potential file in the layout of the binary file
struct NNData {
  std::vector<int>    nlayers, nnodes_max, Wsize, nvalues, nnodes, f_a, iw, iv;
  std::vector<double> W;
  std::vector<char>   description, atomtype;
  std::vector<int>    nenv;
  std::vector<char>   envtypes;
  std::vector<double> Rc_min, Rc_max;
  std::vector<char>   sftype;
  std::vector<int>    nsf, nsfparam, sf;
  std::vector<double> sfparam;
  std::vector<int>    sfenv, neval;
  std::vector<double> sfval_min, sfval_max, sfval_avg, sfval_cov;
  std::vector<char>   file;
  std::vector<int>    normalized;
  std::vector<double> E_scale, E_shift;
  std::vector<int>    nTypes;
  std::vector<char>   typeName;
  std::vector<double> E_atom;
  std::vector<int>    nAtomsTot, nStrucs;
  std::vector<double> E_info;
};

// ---------------------------------------------------------------------------

class FortranText {

  std::vector<std::string> lines;
  std::size_t pos = 0;

  static bool is_sep(char c){ return c == ' ' || c == '\t' || c == ',' || c == '\r' || c == '\n'; }

  static std::vector<std::string> split(const std::string &s){
    std::vector<std::string> t;
    std::size_t i = 0, n = s.size();
    while (i < n){
      while (i < n && is_sep(s[i])) i++;
      if (i >= n) break;
      std::size_t j = i;
      while (j < n && !is_sep(s[j])) j++;
      t.push_back(s.substr(i, j-i));
      i = j;
    }
    return t;
  }

  static bool blank(const std::string &s){
    for (std::size_t i = 0; i < s.size(); i++) if (!std::isspace((unsigned char)s[i])) return false;
    return true;
  }

  // expand a list-directed token: "r*c" -> r copies of c
  static bool expand(const std::string &tok, std::vector<std::string> &out){
    std::size_t star = tok.find('*');
    if (star == std::string::npos || star == 0){ out.push_back(tok); return true; }
    char *end;
    long r = std::strtol(tok.substr(0, star).c_str(), &end, 10);
    if (*end != '\0' || r <= 0) { out.push_back(tok); return true; }
    std::string c = tok.substr(star+1);
    if (c.empty()) return false;   // null values are not supported
    for (long k = 0; k < r; k++) out.push_back(c);
    return true;
  }

 public:

  static std::string trim(const std::string &s){
    std::size_t b = 0, e = s.size();
    while (b < e && std::isspace((unsigned char)s[b])) b++;
    while (e > b && std::isspace((unsigned char)s[e-1])) e--;
    return s.substr(b, e-b);
  }

  static bool parse(const std::string &t, int &v){
    char *end;
    long x = std::strtol(t.c_str(), &end, 10);
    if (end == t.c_str() || *end != '\0') return false;
    v = (int)x;
    return true;
  }

  static bool parse(const std::string &t0, double &v){
    std::string t = t0;
    for (std::size_t i = 0; i < t.size(); i++) if (t[i] == 'D' || t[i] == 'd') t[i] = 'E';
    char *end;
    double x = std::strtod(t.c_str(), &end);
    if (end == t.c_str()) return false;
    if (*end != '\0') {
      // Fortran Ew.d output with a 3-digit exponent drops the letter E: 1.0-100
      if ((*end == '+' || *end == '-') && end != t.c_str()) {
        char *end2;
        long ex = std::strtol(end, &end2, 10);
        if (*end2 != '\0') return false;
        x *= std::pow(10.0, (double)ex);
      } else return false;
    }
    v = x;
    return true;
  }

  bool open(const std::string &name){
    std::ifstream fin(name.c_str());
    if (!fin) return false;
    std::string l;
    lines.clear();
    while (std::getline(fin, l)) lines.push_back(l);
    pos = 0;
    return true;
  }

  bool eof() const { return pos >= lines.size(); }

  // raw next line (one record), no skipping of blank lines
  bool line(std::string &s){
    if (pos >= lines.size()) return false;
    s = trim(lines[pos++]);
    return true;
  }

  // next non-blank line (string records that are never empty)
  bool line_nonblank(std::string &s){
    while (pos < lines.size() && blank(lines[pos])) pos++;
    return line(s);
  }

  // A character record that may have been wrapped over several lines
  // (e.g. list-directed output of a long, blank padded string by some
  // compilers).  The record ends before the first line k for which
  // is_end(k) holds; the lines are joined.  If no such line is found, a
  // single line is taken.
  template <typename F>
  bool string_until(std::string &s, F is_end){
    if (pos >= lines.size()) return false;
    std::size_t k = pos;
    while (k < lines.size() && !is_end(k)) k++;
    if (k >= lines.size() || k == pos) return line(s);
    std::string r;
    for (std::size_t i = pos; i < k; i++){
      std::string t = trim(lines[i]);
      if (t.empty()) continue;
      if (!r.empty()) r += ' ';
      r += t;
    }
    pos = k;
    s = r;
    return true;
  }

  std::size_t nlines() const { return lines.size(); }
  std::vector<std::string> tokens_at(std::size_t k) const {
    return (k < lines.size()) ? split(lines[k]) : std::vector<std::string>();
  }

  static bool is_logical(const std::string &t0){
    std::string t;
    for (std::size_t i = 0; i < t0.size(); i++) t += (char)std::toupper((unsigned char)t0[i]);
    return t == "T" || t == "F" || t == ".TRUE." || t == ".FALSE." || t == "TRUE" || t == "FALSE"
        || t == ".T." || t == ".F.";
  }

  // number of values on the next non-blank line (repeat counts expanded)
  int peek_count(){
    std::size_t p = pos;
    while (p < lines.size() && blank(lines[p])) p++;
    if (p >= lines.size()) return 0;
    std::vector<std::string> tk = split(lines[p]), ex;
    for (std::size_t i = 0; i < tk.size(); i++) if (tk[i] != "/") expand(tk[i], ex);
    return (int)ex.size();
  }

  // read one record of n values; the record may continue over several
  // lines; the rest of the last line is discarded (list-directed rules)
  template <typename T>
  bool values(int n, std::vector<T> &v){
    v.clear();
    if (n < 0) return false;
    if (n == 0) return true;
    while ((int)v.size() < n){
      if (pos >= lines.size()) return false;
      std::vector<std::string> tk = split(lines[pos++]), ex;
      for (std::size_t i = 0; i < tk.size(); i++){
        if (tk[i] == "/") break;
        if (!expand(tk[i], ex)) return false;
      }
      for (std::size_t i = 0; i < ex.size() && (int)v.size() < n; i++){
        T x;
        if (!parse(ex[i], x)) return false;
        v.push_back(x);
      }
    }
    return true;
  }

  template <typename T>
  bool value(T &x){
    std::vector<T> v;
    if (!values(1, v)) return false;
    x = v[0];
    return true;
  }

  // first token of the next non-blank line (e.g. a logical)
  bool token(std::string &s){
    while (pos < lines.size() && blank(lines[pos])) pos++;
    if (pos >= lines.size()) return false;
    std::vector<std::string> tk = split(lines[pos++]);
    s = tk.empty() ? "" : tk[0];
    return true;
  }

  // n element names, one per line or several per line.  Names concatenated
  // without separator by list-directed output of character arrays
  // (e.g. "TiO") are split at capital letters.
  bool names(int n, std::vector<std::string> &v){
    v.clear();
    while ((int)v.size() < n){
      while (pos < lines.size() && blank(lines[pos])) pos++;
      if (pos >= lines.size()) return false;
      std::vector<std::string> tk = split(lines[pos++]);
      for (std::size_t i = 0; i < tk.size() && (int)v.size() < n; i++){
        const std::string &t = tk[i];
        // split "TiO" -> "Ti","O" only if the token is a sequence of
        // chemical-symbol like pieces [A-Z][a-z]?
        std::vector<std::string> pieces;
        bool ok = std::isupper((unsigned char)t[0]) != 0;
        for (std::size_t k = 0; ok && k < t.size(); ){
          if (!std::isupper((unsigned char)t[k])) { ok = false; break; }
          std::size_t l = 1;
          if (k+1 < t.size() && std::islower((unsigned char)t[k+1])) l = 2;
          pieces.push_back(t.substr(k, l));
          k += l;
        }
        if (ok && pieces.size() > 1) {
          for (std::size_t k = 0; k < pieces.size() && (int)v.size() < n; k++) v.push_back(pieces[k]);
        } else {
          v.push_back(t);
        }
      }
    }
    return true;
  }

};

// ---------------------------------------------------------------------------

inline std::vector<char> s2vc(const std::string &s){ return std::vector<char>(s.begin(), s.end()); }

// fixed-width character array as written by Fortran (character(len=w) :: a(n))
inline std::vector<char> names2vc(const std::vector<std::string> &v){
  std::size_t w = 2;
  for (std::size_t i = 0; i < v.size(); i++) if (v[i].size() > w) w = v[i].size();
  std::vector<char> c;
  for (std::size_t i = 0; i < v.size(); i++){
    std::string s = v[i];
    s.resize(w, ' ');
    c.insert(c.end(), s.begin(), s.end());
  }
  return c;
}

// read an ASCII potential file.  fmt: FMT_ASCII (auto-distinguish),
// FMT_ASCII_PYTORCH or FMT_ASCII_AENET.  On return fmt holds the layout used.
inline bool read_nn_ascii(const std::string &file_name, int &fmt, NNData &d, std::string &msg){

  FortranText in;
  if (!in.open(file_name)) { msg = "cannot open " + file_name; return false; }

#define AENET_ASCII_REQUIRE(cond, what) \
  if (!(cond)) { msg = std::string("error reading ") + what + " in " + file_name \
                 + " (" + format_name(fmt) + ")"; return false; }

  int nlayers, nnodes_max, Wsize, nvalues;
  AENET_ASCII_REQUIRE(in.value(nlayers),    "nlayers");
  AENET_ASCII_REQUIRE(in.value(nnodes_max), "nnodes_max");
  AENET_ASCII_REQUIRE(in.value(Wsize),      "Wsize");
  AENET_ASCII_REQUIRE(in.value(nvalues),    "nvalues");
  AENET_ASCII_REQUIRE(nlayers >= 2 && Wsize > 0, "network size");
  d.nlayers.assign(1, nlayers);
  d.nnodes_max.assign(1, nnodes_max);
  d.Wsize.assign(1, Wsize);
  d.nvalues.assign(1, nvalues);

  AENET_ASCII_REQUIRE(in.values(nlayers,   d.nnodes), "nnodes");
  AENET_ASCII_REQUIRE(in.values(nlayers-1, d.f_a),    "activation functions");
  AENET_ASCII_REQUIRE(in.values(nlayers,   d.iw),     "iw");
  AENET_ASCII_REQUIRE(in.values(nlayers,   d.iv),     "iv");

  if (fmt != FMT_ASCII_PYTORCH && fmt != FMT_ASCII_AENET) {
    // aenet standard writes W with '(4(1x,ES24.17))': 4 values per line
    int c = in.peek_count();
    fmt = (Wsize > 4 && c == 4) ? FMT_ASCII_AENET : FMT_ASCII_PYTORCH;
  }

  AENET_ASCII_REQUIRE(in.values(Wsize, d.W), "W");

  // ---- structural fingerprint setup ----
  std::string s;
  // description: ends before "atomtype" (one short token) followed by
  // "nenv" (one positive integer)
  AENET_ASCII_REQUIRE(in.string_until(s, [&in](std::size_t k){
      std::vector<std::string> a = in.tokens_at(k), b = in.tokens_at(k+1);
      int n;
      return a.size() == 1 && a[0].size() <= 3 && b.size() == 1
             && FortranText::parse(b[0], n) && n > 0;
    }), "description");
  d.description = s2vc(s);
  AENET_ASCII_REQUIRE(in.line_nonblank(s), "atomtype");
  d.atomtype = s2vc(s);
  int nenv;
  AENET_ASCII_REQUIRE(in.value(nenv) && nenv > 0, "nenv");
  d.nenv.assign(1, nenv);
  std::vector<std::string> nm;
  AENET_ASCII_REQUIRE(in.names(nenv, nm), "envtypes");
  d.envtypes = names2vc(nm);
  AENET_ASCII_REQUIRE(in.values(1, d.Rc_min), "Rc_min");
  AENET_ASCII_REQUIRE(in.values(1, d.Rc_max), "Rc_max");
  AENET_ASCII_REQUIRE(in.line_nonblank(s), "sftype");
  d.sftype = s2vc(s);
  int nsf, nsfparam;
  AENET_ASCII_REQUIRE(in.value(nsf) && nsf > 0,           "nsf");
  AENET_ASCII_REQUIRE(in.value(nsfparam) && nsfparam > 0, "nsfparam");
  d.nsf.assign(1, nsf);
  d.nsfparam.assign(1, nsfparam);
  AENET_ASCII_REQUIRE(in.values(nsf, d.sf),                "sf");
  AENET_ASCII_REQUIRE(in.values(nsfparam*nsf, d.sfparam),  "sfparam");
  int nsfenv = (fmt == FMT_ASCII_AENET) ? nenv*nsf : 2*nsf;
  AENET_ASCII_REQUIRE(in.values(nsfenv, d.sfenv),          "sfenv");
  AENET_ASCII_REQUIRE(in.values(1, d.neval),               "neval");
  AENET_ASCII_REQUIRE(in.values(nsf, d.sfval_min),         "sfval_min");
  AENET_ASCII_REQUIRE(in.values(nsf, d.sfval_max),         "sfval_max");
  AENET_ASCII_REQUIRE(in.values(nsf, d.sfval_avg),         "sfval_avg");
  AENET_ASCII_REQUIRE(in.values(nsf, d.sfval_cov),         "sfval_cov");

  // ---- training set information ----
  // training set file name: ends before "normalized" (a logical) followed
  // by "scale" (a real number)
  AENET_ASCII_REQUIRE(in.string_until(s, [&in](std::size_t k){
      std::vector<std::string> a = in.tokens_at(k), b = in.tokens_at(k+1);
      double x;
      return a.size() == 1 && FortranText::is_logical(a[0]) && b.size() == 1
             && FortranText::parse(b[0], x);
    }), "training set file name");
  d.file = s2vc(s);
  AENET_ASCII_REQUIRE(in.token(s), "normalized");
  {
    std::string u;
    for (std::size_t i = 0; i < s.size(); i++) u += (char)std::toupper((unsigned char)s[i]);
    d.normalized.assign(1, (u.find('T') != std::string::npos) ? 1 : 0);
  }
  AENET_ASCII_REQUIRE(in.values(1, d.E_scale), "scale");
  AENET_ASCII_REQUIRE(in.values(1, d.E_shift), "shift");
  int ntypes;
  AENET_ASCII_REQUIRE(in.value(ntypes) && ntypes > 0, "nTypes");
  d.nTypes.assign(1, ntypes);
  AENET_ASCII_REQUIRE(in.names(ntypes, nm), "type names");
  d.typeName = names2vc(nm);
  AENET_ASCII_REQUIRE(in.values(ntypes, d.E_atom), "E_atom");
  // remaining records are informative only
  if (!in.values(1, d.nAtomsTot)) d.nAtomsTot.assign(1, 0);
  if (!in.values(1, d.nStrucs))   d.nStrucs.assign(1, 0);
  if (!in.values(3, d.E_info))    d.E_info.assign(3, 0.0);

  // consistency checks
  AENET_ASCII_REQUIRE(d.sfparam[1] >= 0 && d.sfparam[3] >= 0, "sfparam (Chebyshev orders)");
  {
    int nGr = (int)d.sfparam[1] + 1, nGa = (int)d.sfparam[3] + 1;
    int nG  = (nenv > 1) ? 2*(nGr + nGa) : nGr + nGa;
    AENET_ASCII_REQUIRE(nG == nsf && d.nnodes[0] == nsf, "descriptor size (nsf / Chebyshev orders / input layer)");
  }

#undef AENET_ASCII_REQUIRE

  return true;
}

} // namespace AENET_ASCII

#endif
