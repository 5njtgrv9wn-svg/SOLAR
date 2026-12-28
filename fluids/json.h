// Small strict JSON reader. Throws std::runtime_error with the line number on any mistake.
#pragma once
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

struct Json {
  enum Type { Null, Bool, Number, String, Array, Object } type = Null;
  bool b = false;
  double num = 0;
  std::string str;
  std::vector<Json> arr;
  std::map<std::string, Json> obj;
  bool has(const std::string& k) const { return type == Object && obj.count(k); }
  const Json& at(const std::string& k) const {
    auto it = obj.find(k);
    if (type != Object || it == obj.end()) throw std::runtime_error("missing key \"" + k + "\"");
    return it->second;
  }
  double number(const std::string& k) const {
    const Json& v = at(k);
    if (v.type != Number) throw std::runtime_error("\"" + k + "\" must be a number");
    return v.num;
  }
  std::string text(const std::string& k) const {
    const Json& v = at(k);
    if (v.type != String) throw std::runtime_error("\"" + k + "\" must be a string");
    return v.str;
  }
  bool is_null(const std::string& k) const { return !has(k) || at(k).type == Null; }
};

class JsonParser {
  const std::string& s; size_t p = 0; int depth = 0;
  [[noreturn]] void fail(const std::string& m) const {
    int line = 1;
    for (size_t i = 0; i < p && i < s.size(); i++) line += s[i] == '\n';
    throw std::runtime_error("JSON line " + std::to_string(line) + ": " + m);
  }
  void ws() { while (p < s.size() && strchr(" \t\r\n", s[p]) && s[p]) p++; }
  char peek() { ws(); if (p >= s.size()) fail("unexpected end of file"); return s[p]; }
  void expect(char c) { if (peek() != c) fail(std::string("expected '") + c + "', found '" + s[p] + "'"); p++; }
  bool word(const char* w) { size_t n = strlen(w); if (s.compare(p, n, w) == 0) { p += n; return true; } return false; }
  std::string string() {
    expect('"');
    std::string r;
    while (true) {
      if (p >= s.size()) fail("string not closed");
      char c = s[p++];
      if (c == '"') return r;
      if ((unsigned char)c < 32) fail("control character in string");
      if (c != '\\') { r += c; continue; }
      if (p >= s.size()) fail("string not closed");
      c = s[p++];
      switch (c) {
        case '"': case '\\': case '/': r += c; break;
        case 'n': r += '\n'; break;
        case 't': r += '\t'; break;
        case 'r': r += '\r'; break;
        case 'b': r += '\b'; break;
        case 'f': r += '\f'; break;
        case 'u': {
          if (p + 4 > s.size()) fail("bad \\u escape");
          char* end; std::string h = s.substr(p, 4); long u = strtol(h.c_str(), &end, 16);
          if (*end) fail("bad \\u escape");
          p += 4;
          if (u < 0x80) r += char(u);
          else if (u < 0x800) { r += char(0xC0 | (u >> 6)); r += char(0x80 | (u & 63)); }
          else { r += char(0xE0 | (u >> 12)); r += char(0x80 | ((u >> 6) & 63)); r += char(0x80 | (u & 63)); }
          break;
        }
        default: fail("bad escape");
      }
    }
  }
  Json value() {
    if (++depth > 100) fail("nested too deeply");
    Json v; char c = peek();
    if (c == '{') {
      p++; v.type = Json::Object;
      if (peek() == '}') p++;
      else while (true) {
        if (peek() != '"') fail("expected a key in quotes");
        std::string k = string(); expect(':');
        if (v.obj.count(k)) fail("key \"" + k + "\" appears twice");
        v.obj[k] = value();
        if (peek() == ',') { p++; continue; }
        expect('}'); break;
      }
    } else if (c == '[') {
      p++; v.type = Json::Array;
      if (peek() == ']') p++;
      else while (true) {
        v.arr.push_back(value());
        if (peek() == ',') { p++; continue; }
        expect(']'); break;
      }
    } else if (c == '"') { v.type = Json::String; v.str = string(); }
    else if (word("true")) { v.type = Json::Bool; v.b = true; }
    else if (word("false")) { v.type = Json::Bool; }
    else if (word("null")) {}
    else {
      if (c != '-' && (c < '0' || c > '9')) fail(std::string("unexpected '") + c + "'");
      const char* b = s.c_str() + p; char* e;
      v.type = Json::Number; v.num = strtod(b, &e);
      if (e == b || !std::isfinite(v.num)) fail("bad number");
      p += size_t(e - b);
    }
    depth--;
    return v;
  }
 public:
  explicit JsonParser(const std::string& text) : s(text) {}
  Json parse() { Json v = value(); ws(); if (p != s.size()) fail("text after the end"); return v; }
};

inline std::string read_text(const std::string& path) {
  std::ifstream f(path, std::ios::binary);
  if (!f) throw std::runtime_error("cannot open " + path);
  std::stringstream ss; ss << f.rdbuf();
  return ss.str();
}
inline Json read_json(const std::string& path) {
  std::string t = read_text(path);
  try { return JsonParser(t).parse(); }
  catch (std::exception& e) { throw std::runtime_error(path + ": " + e.what()); }
}
