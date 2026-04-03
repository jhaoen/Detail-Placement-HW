#include <algorithm>
#include <array>
#include <cassert>
#include <cfloat>
#include <chrono>
#include <climits>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <queue>
#include <set>
#include <system_error>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <atomic>
#include <limits>
#include <ostream>
#include <random>
#include <shared_mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

using namespace std;

static int64_t gcdInt64(int64_t a, int64_t b) {
  a = std::llabs(a);
  b = std::llabs(b);
  while (b != 0) {
    int64_t t = a % b;
    a = b;
    b = t;
  }
  return a == 0 ? 1 : a;
}

struct IOPin {
  string name;
  int64_t center_x, center_y;
};

struct Site {
  Site(string &name, string &class_type, int64_t w, int64_t h)
      : name(name), class_type(class_type), width(w), height(h) {}
  string name;
  string class_type;
  int64_t width;
  int64_t height;
};

struct Row {
  Row(string &name, int64_t x, int64_t y, string &orientation, int64_t width,
      int64_t height, int64_t site_step)
      : name(name), up_row(""), down_row(""), x(x), y(y),
        orientation(orientation), width(width), height(height),
        site_step(site_step) {}

  string name;
  string up_row;
  string down_row;
  int64_t x;
  int64_t y;
  string orientation;
  int64_t width;
  int64_t height;
  int64_t site_step; // Site-to-site distance (STEP from DEF)
};

struct PIN {
  PIN() {}
  PIN(string name, const vector<pair<int64_t, int64_t>> &rects) {

    this->name = name;

    int64_t min_x = INT_MAX;
    int64_t min_y = INT_MAX;
    int64_t max_x = INT_MIN;
    int64_t max_y = INT_MIN;

    for (auto &p : rects) {
      min_x = min(p.first, min_x);
      min_y = min(p.second, min_y);
      max_x = max(p.first, max_x);
      max_y = max(p.second, max_y);
    }

    this->center_x = (min_x + max_x) / 2;
    this->center_y = (min_y + max_y) / 2;
  }
  string name;
  int64_t center_x, center_y;
};

struct MACRO {

  MACRO(const string &name, const string &class_type, int64_t width,
        int64_t height, const string &site,
        const unordered_set<string> &symmetry)
      : name(name), class_type(class_type), width(width), height(height),
        site(site), symmetry(symmetry) {}
  string name;
  string class_type;
  int64_t width;
  int64_t height;
  string site;
  unordered_set<string> symmetry;
  unordered_map<string, PIN> pins;
};

struct Instance {
  string name;
  string macro_name;
  int64_t x;
  int64_t y;
  string orientation;
  bool is_fixed;
};

struct FixedMacroBBox {
  string inst_name;
  int64_t x_min;
  int64_t x_max;
  int64_t y_min;
  int64_t y_max;
};

struct NetConnection {

  enum class Type {
    INSTANCE_PIN, // instance terminal
    IO_PIN        // I/O pad
  };

  Type type;

  string instance_name;
  string pin_name;
  string io_pin_name;

  NetConnection(const string &inst_or_pin, const string &pin) {
    if (inst_or_pin == "PIN") {
      type = Type::IO_PIN;
      io_pin_name = pin;
    } else {
      type = Type::INSTANCE_PIN;
      instance_name = inst_or_pin;
      pin_name = pin;
    }
  }
};

struct Net {
  Net(const string &n) : name(n) {}
  string name;
  vector<unique_ptr<NetConnection>> connections;
  int64_t min_x, min_y, max_x, max_y;
};

class IndependentSet {
public:
  IndependentSet(const unordered_map<string, unique_ptr<Row>> &row_map) {

    for (auto &p : row_map) {
      parent.emplace(p.first, p.first);
      size.emplace(p.first, -1);
    }
  }

  string Find(const string &x) {
    if (parent[x] != x) {
      parent[x] = Find(parent[x]);
    }
    return parent[x];
  }

  void Union(const string &x, const string &y) {
    string rootX = Find(x);
    string rootY = Find(y);

    if (rootX != rootY) {
      int sizeX = -size[rootX];
      int sizeY = -size[rootY];

      if (sizeX < sizeY) {
        parent[rootX] = rootY;
        size[rootY] = -(sizeX + sizeY);
      } else {
        parent[rootY] = rootX;
        size[rootX] = -(sizeX + sizeY);
      }
    }
  }

  vector<vector<string>> getIndependentSet() {

    unordered_map<string, int> root_to_idx;
    int idx = 0;

    for (auto &pair : parent) {
      string root = Find(pair.first);
      if (root_to_idx.find(root) == root_to_idx.end()) {
        root_to_idx[root] = idx++;
      }
    }

    vector<vector<string>> sets(root_to_idx.size());

    for (auto &pair : parent) {
      string root = Find(pair.first);
      sets[root_to_idx[root]].push_back(pair.first);
    }

    return sets;
  }

private:
  unordered_map<string, string> parent;
  unordered_map<string, int> size;
};

struct SwapCandidate {
  enum Type { CELL, SPACE, NONE };
  Type type = NONE;
  string cell_name;
  pair<int64_t, int64_t> space_pos;
  string row_name;
  int64_t gain = LLONG_MIN;
  unordered_map<string, pair<int64_t, int64_t>> overrides;
  unordered_map<string, string> override_rows;
};

class DetailPlacer {
public:
  int degray_count = 0;
  DetailPlacer(string &, string &, string &);
  void DetailPlace();

private:
  vector<string> splitLineBySpace(string &);
  vector<pair<string, string>> parseConnections(string &);
  void parseLEF(string &);
  void parseDEF(string &);
  void writeDEF(string &, string &);
  void buildRowNeighbors();

  // For Local Reordering
  int WINDOW_SIZE = 4;
  int64_t calculateSwapHPWL(const string &, const string &);
  void concurrentLocalReordering();
  void processRow(const string &);
  void slidingWindowReorder(Row *, vector<string> &);
  bool computeSwapAdjustedPositions(Row *, Instance *, Instance *, int64_t,
                                    int64_t, int64_t, int64_t, int64_t &,
                                    int64_t &);
  bool legalizedPermutationHPWL(
      Row *row, const vector<string> &window_cells, int64_t left_limit,
      int64_t right_limit, int64_t &baseline_hpwl, int64_t &best_hpwl,
      vector<string> &best_order,
      unordered_map<string, pair<int64_t, int64_t>> &best_overrides);
  bool dpPlaceRow(Row *row, vector<string> &cells);
  bool greedyLegalizeRow(const string &row_name);
  void concurrentPlaceRow();
  int64_t clampToRange(int64_t value, int64_t lower, int64_t upper) const;
  bool isSiteAligned(const Row *row, int64_t x) const;
  int64_t snapToSite(const Row *row, int64_t x, int64_t cell_width,
                     bool round_up) const;
  vector<vector<string>> partitionIndependentRows();

  // For Independent Set Matching
  vector<string> findMaximalIndependentSet(int);
  void concurrentIndependentSetMatching();
  vector<vector<string>> KMeansPartition(const vector<string> &, int, int);
  vector<int> AuctionAlgorithm(vector<vector<int64_t>> &, double);
  vector<vector<int64_t>> buildCostMatrix(const vector<string> &partition);
  void solveBipartiteMatching(vector<string> &partition);
  void applyAssignment(vector<string> &, vector<int> &,
                       const vector<vector<int64_t>> &);
  void buildFixedMacroIndex();

  // For Global Swap
  size_t MAX_GLOBAL_SWAP_CELLS = 7000;
  size_t MAX_VERTICAL_SWAP_CELLS = 30000;
  void concurrentGlobalSwap();
  bool legalizeByShifting(const string &row_name, const string &skip_cell,
                          const string &candidate_name, int64_t &candidate_x,
                          int64_t candidate_width);
  array<pair<int64_t, int64_t>, 2> calcSearchRegion(const string &);
  SwapCandidate
  getBestCandidateForCell(const string &,
                          const array<pair<int64_t, int64_t>, 2> &);
  SwapCandidate
  findBestCellSwapInRow(const string &row_name, const string &cell_name,
                        const array<pair<int64_t, int64_t>, 2> &search_region,
                        Instance *cell_inst, Row *row_has_cell);
  SwapCandidate
  findBestSpaceInRow(const string &row_name, const string &cell_name,
                     const array<pair<int64_t, int64_t>, 2> &search_region,
                     Instance *cell_inst, int64_t cell_width, int64_t orig_wl);
  void applyCandidate(const vector<pair<int64_t, string>> &cell_with_heat,
                      const vector<SwapCandidate> &candidates);
  size_t buildHotCellList(size_t max_cells);
  bool hasMovedNeighbor(const string &cell_name,
                        const unordered_set<string> &already_moved) const;
  int64_t
  estimateCellHPWLinRegion(const string &cell_name,
                           const array<pair<int64_t, int64_t>, 2> &region);
  string findClosestRowByY(int64_t y) const;

  // For Vertical Swap
  void concurrentVerticalSwap();
  SwapCandidate findVerticalSwapCandidate(
      const string &cell_name, const string &target_row_name,
      const array<pair<int64_t, int64_t>, 2> &search_region);

  // Calculate HPWL
  int64_t calculateHPWL();
  int64_t calculateNetHPWL(Net *);
  int64_t calculateWindowHPWL(const vector<string> &);
  int64_t calculateCellWL(const string &);
  int64_t calculateSwapHPWLWithOverrides(
      const string &, const string &,
      const unordered_map<string, pair<int64_t, int64_t>> &) const;
  int64_t calculateCellWLWithOverrides(
      const string &,
      const unordered_map<string, pair<int64_t, int64_t>> &) const;
  int64_t calcNetHPWLWithOverrides(
      const string &,
      const unordered_map<string, pair<int64_t, int64_t>> &) const;
  int64_t findMinWithDelta(const std::map<int64_t, int> &,
                           const std::map<int64_t, int> &) const;
  int64_t findMaxWithDelta(const std::map<int64_t, int> &,
                           const std::map<int64_t, int> &) const;
  int64_t initializeNetBoundingBoxes();
  void updateNetBoundingBoxesAfterMove(
      const unordered_map<string, pair<int64_t, int64_t>> &old_positions,
      const unordered_set<string> &affected_cells);
  void gatherNetDeltaForCell(
      const string &, const pair<int64_t, int64_t> &,
      const pair<int64_t, int64_t> &,
      unordered_map<string,
                    pair<std::map<int64_t, int>, std::map<int64_t, int>>> &)
      const;
  pair<int64_t, int64_t> getInstancePositionWithOverrides(
      const string &,
      const unordered_map<string, pair<int64_t, int64_t>> &) const;

  // Placement legality check
  bool isPlacementLegal(Instance *inst, int64_t new_x, Row *row,
                        const string &skip_a, const string &skip_b);
  bool canFlipOrientation(const string &macro_name,
                          const string &current_orientation,
                          const string &target_orientation);
  bool isRowOverlapFree(const string &) const;
  bool areRowsOverlapFree(const vector<string> &) const;
  int64_t getRowCurrentWidth(const string &row_name) const;
  unordered_map<string, int64_t> buildRowDeltaForCandidate(
      const SwapCandidate &candidate,
      const unordered_map<string, string> &old_row_map) const;
  bool wouldOverflowRows(
      const unordered_map<string, int64_t> &row_width_delta) const;

  // Utility function
  string formatNumber(int64_t num);
  void updateInstRowMapping(const string &, const string &);
  void buildAllRowOccupants();
  void rebuildRowOccupantsForRow(const string &row_name);
  void ensureRowOccupantsReady(const string &row_name);
  void markRowDirty(const string &row_name);
  bool checkOverlap();

  int64_t units;
  unordered_map<string, unique_ptr<MACRO>> macro_map;
  unordered_map<string, unique_ptr<Row>> row_map;
  unordered_map<string, unique_ptr<Site>> site_map;
  unordered_map<string, unique_ptr<Instance>> instance_map;
  unordered_map<string, unique_ptr<Net>> net_map;
  unordered_map<string, unique_ptr<IOPin>> pin_map;
  unordered_map<string, unordered_set<string>> adj_list;

  unordered_map<string, string> inst_to_row;
  unordered_map<string, unordered_set<string>> inst_to_nets;
  unordered_map<string, vector<string>> inst_in_row;
  unordered_map<string, int64_t> row_site_width;
  map<int64_t, string> y_to_row;

  vector<FixedMacroBBox> fixed_macros;
  unordered_map<string, vector<const FixedMacroBBox *>> row_fixed_macros;

  struct RowOccupant {
    int64_t center_x;
    string inst_name;
  };

  struct RowOccupantLess {
    bool operator()(const RowOccupant &lhs, const RowOccupant &rhs) const {
      if (lhs.center_x != rhs.center_x)
        return lhs.center_x < rhs.center_x;
      return lhs.inst_name < rhs.inst_name;
    }
  };

  unordered_map<string, std::set<RowOccupant, RowOccupantLess>>
      row_sorted_occupants;
  unordered_map<string, bool> row_sorted_dirty;
  mutable std::shared_timed_mutex row_data_mutex;
  unordered_map<string, vector<string>> row_conflict_graph;
  unordered_map<string, int64_t> row_usage_cache; // Cache for row width usage

  struct NetAxisData {
    std::map<int64_t, int> x_counts;
    std::map<int64_t, int> y_counts;
  };
  unordered_map<string, NetAxisData> net_axis_data;
  unordered_map<string, int64_t> net_hpwl_cache;

  int64_t die_area_x_min;
  int64_t die_area_y_min;
  int64_t die_area_x_max;
  int64_t die_area_y_max;
  int64_t total_hpwl;
  mt19937 rng_seed;

  string IN_DEF;
  string OUT_DEF;
  int64_t INVALID = LLONG_MIN;
  int64_t preprocess_time_ms = 0;

  struct NetBBoxData {
    std::map<int64_t, int> x_counts;
    std::map<int64_t, int> y_counts;
  };
  unordered_map<string, NetBBoxData> net_bbox_data;

  vector<string> all_cells;
  vector<pair<string, Net *>> nets_vec;
  vector<string> row_names;
  vector<pair<int64_t, string>> cell_with_heat;
  vector<array<pair<int64_t, int64_t>, 2>> search_regions;
  vector<SwapCandidate> candidates;
};

DetailPlacer::DetailPlacer(string &lef_file, string &def_file, string &out_def)
    : rng_seed(42), IN_DEF(def_file), OUT_DEF(out_def) {

  auto start_time = chrono::steady_clock::now();

  this->parseLEF(lef_file);
  this->parseDEF(def_file);
  this->buildRowNeighbors();
  this->total_hpwl = this->initializeNetBoundingBoxes();

  // Print all unordered_map size to validate
  cout << "=== Parsing Validation ===" << endl;
  cout << "macro_map size: " << this->macro_map.size() << endl;
  cout << "site_map size: " << this->site_map.size() << endl;
  cout << "row_map size: " << this->row_map.size() << endl;
  cout << "instance_map size: " << this->instance_map.size() << endl;
  cout << "net_map size: " << this->net_map.size() << endl;
  cout << "pin_map size: " << this->pin_map.size() << endl;

  // create instance to row mapping  (優化：單迴圈)
  for (auto &[row_name, row_ptr] : this->row_map) {
    y_to_row.emplace(row_ptr->y, row_name);
  }

  for (auto &[inst_name, inst_ptr] : this->instance_map) {
    all_cells.emplace_back(inst_name);
    auto row_it = y_to_row.upper_bound(inst_ptr->y);
    if (row_it == y_to_row.begin())
      continue;
    --row_it; // row y <= inst y
    const string &row_name = row_it->second;
    Row *row_ptr = row_map[row_name].get();
    int64_t height = macro_map[inst_ptr->macro_name]->height;
    if (inst_ptr->y + height <= row_ptr->y + row_ptr->height) {
      this->inst_to_row.emplace(inst_name, row_name);
      inst_in_row[row_name].emplace_back(inst_name);
    }
  }

  buildFixedMacroIndex();

  // Initialize row usage cache
  for (const auto &[row_name, _] : row_map) {
    row_usage_cache[row_name] = 0;
  }
  for (const auto &[inst_name, inst_ptr] : instance_map) {
    if (inst_ptr->is_fixed)
      continue;
    auto row_it = inst_to_row.find(inst_name);
    if (row_it == inst_to_row.end())
      continue;
    auto macro_it = macro_map.find(inst_ptr->macro_name);
    if (macro_it == macro_map.end())
      continue;
    row_usage_cache[row_it->second] += macro_it->second->width;
  }

  auto end_time = chrono::steady_clock::now();
  preprocess_time_ms =
      chrono::duration_cast<chrono::milliseconds>(end_time - start_time)
          .count();
  cout << "[Timing] Preprocess took " << preprocess_time_ms << " ms" << endl;
}

vector<string> DetailPlacer::splitLineBySpace(string &line) {

  vector<string> result;
  result.reserve(16); // Pre-allocate common case

  size_t start = 0;
  size_t len = line.length();

  // Skip leading spaces
  while (start < len && line[start] == ' ') {
    start++;
  }

  // Manual tokenization using emplace_back with iterators (avoid substr copy)
  for (size_t i = start; i < len; i++) {
    if (line[i] == ' ') {
      if (i > start) {
        result.emplace_back(line.begin() + start, line.begin() + i);
      }
      start = i + 1;
    }
  }

  // Add last token
  if (start < len) {
    result.emplace_back(line.begin() + start, line.end());
  }

  return result;
}

vector<pair<string, string>> DetailPlacer::parseConnections(string &line) {

  vector<string> tokens = this->splitLineBySpace(line);
  vector<pair<string, string>> result;
  result.reserve(8); // Pre-allocate common case

  for (size_t i = 0; i < tokens.size(); i++) {
    if (tokens[i] == ")" && i >= 2) {
      result.emplace_back(tokens[i - 2], tokens[i - 1]);
    }
  }

  return result;
}

void DetailPlacer::parseLEF(string &lef_file) {

  // Use dynamic allocation for large buffer to avoid stack overflow
  constexpr size_t BUFFER_SIZE = 2 * 1024 * 1024; // 2MB buffer
  vector<char> buffer(BUFFER_SIZE);

  ifstream ifs(lef_file);
  ifs.rdbuf()->pubsetbuf(buffer.data(), BUFFER_SIZE);

  if (!ifs.is_open()) {
    throw runtime_error("Cannot open LEF file: " + lef_file);
  }

  string line;
  string current_macro_name = "";
  bool in_macro = false;
  string macro_class = "";
  string macro_site = "";
  int64_t macro_width = 0;
  int64_t macro_height = 0;
  unordered_set<string> macro_symmetry;
  bool found_micros = false;

  vector<PIN> pins_in_macro;

  while (getline(ifs, line)) {

    if (!found_micros && line.find("DATABASE MICRONS") != string::npos) {

      vector<string> parseResult = this->splitLineBySpace(line);
      this->units = stoll(parseResult[2]);
      found_micros = true;

    } else if (line.find("SITE ") == 0) {

      stringstream ss(line);
      string keyword, site_name;
      ss >> keyword >> site_name;

      string site_class = "";
      int64_t site_width = 0;
      int64_t site_height = 0;

      while (getline(ifs, line)) {
        if (line.find("END " + site_name) == 0) {
          if (site_width > 0 && site_height > 0) {
            this->site_map.emplace(site_name,
                                   make_unique<Site>(site_name, site_class,
                                                     site_width, site_height));
          }
          break;
        }

        if (line.find("CLASS") != string::npos) {
          vector<string> tokens = this->splitLineBySpace(line);
          if (tokens.size() >= 2) {
            site_class = tokens[1];
          }
        } else if (line.find("SIZE") != string::npos) {
          vector<string> tokens = this->splitLineBySpace(line);
          if (tokens.size() >= 5 && tokens[2] == "BY") {
            try {
              site_width = static_cast<int64_t>(stod(tokens[1]) * this->units);
              site_height = static_cast<int64_t>(stod(tokens[3]) * this->units);
            } catch (const std::exception &e) {
              cerr << "Error parsing SITE SIZE: " << line << endl;
            }
          }
        }
      }

    } else if (line.find("MACRO ") == 0) {

      in_macro = true;
      stringstream ss(line);
      string keyword;
      ss >> keyword >> current_macro_name;

      macro_class = "";
      macro_site = "";
      macro_width = 0;
      macro_height = 0;
      pins_in_macro.clear();

    } else if (in_macro) {

      if (line.find("END " + current_macro_name) == 0) {

        if (macro_width > 0 && macro_height > 0) {

          auto macro =
              make_unique<MACRO>(current_macro_name, macro_class, macro_width,
                                 macro_height, macro_site, macro_symmetry);

          for (const auto &pin : pins_in_macro) {
            macro->pins[pin.name] = pin;
          }

          this->macro_map.emplace(current_macro_name, std::move(macro));
        }

        in_macro = false;
        current_macro_name = "";
        macro_symmetry.clear();
        continue;
      }

      if (line.find("CLASS") != string::npos) {
        vector<string> tokens = this->splitLineBySpace(line);
        macro_class = tokens[1];
      }

      else if (line.find("SIZE") != string::npos) {
        vector<string> tokens = this->splitLineBySpace(line);
        // SIZE格式: "SIZE width BY height ;"
        try {
          macro_width = static_cast<int64_t>(stod(tokens[1]) * this->units);
          macro_height = static_cast<int64_t>(stod(tokens[3]) * this->units);
        } catch (const std::exception &e) {
          cerr << "Error parsing SIZE: " << line << endl;
          cerr << "Tokens: ";
          for (const auto &t : tokens)
            cerr << t << " ";
          cerr << endl;
        }
      }

      else if (line.find("SYMMETRY") != string::npos) {
        vector<string> tokens = this->splitLineBySpace(line);
        macro_symmetry.insert(tokens.begin() + 1, tokens.end());
      }

      else if (line.find("SITE") != string::npos) {
        vector<string> tokens = this->splitLineBySpace(line);
        if (tokens.size() >= 2) {
          macro_site = tokens[1];
        }
      }

      else if (line.find("PIN ") != string::npos &&
               line.find("PINS ") == string::npos) {

        vector<string> tokens = this->splitLineBySpace(line);

        string pin_name = tokens[1];
        vector<pair<int64_t, int64_t>> rects; // record all points of a pin

        // read PIN content until END pin_name
        while (getline(ifs, line)) {

          vector<string> tokens = this->splitLineBySpace(line);

          // end of PIN
          if (line.find("END " + pin_name) != string::npos) {
            PIN pin(pin_name, rects);
            pins_in_macro.push_back(pin);
            break;
          }

          if (tokens.size() >= 5 && tokens[0] == "RECT") {

            int64_t x_min = static_cast<int64_t>(stod(tokens[1]) * this->units);

            int64_t y_min = static_cast<int64_t>(stod(tokens[2]) * this->units);

            int64_t x_max = static_cast<int64_t>(stod(tokens[3]) * this->units);

            int64_t y_max = static_cast<int64_t>(stod(tokens[4]) * this->units);

            int64_t half_x = (x_min + x_max) / 2;
            int64_t half_y = (y_min + y_max) / 2;
            rects.push_back({half_x, half_y});
          }
        }
      }
    }
  }

  ifs.close();
}

void DetailPlacer::parseDEF(string &def_file) {

  // Use dynamic allocation for large buffer to avoid stack overflow
  constexpr size_t BUFFER_SIZE = 2 * 1024 * 1024; // 2MB buffer
  vector<char> buffer(BUFFER_SIZE);

  ifstream ifs(def_file);
  ifs.rdbuf()->pubsetbuf(buffer.data(), BUFFER_SIZE);

  if (!ifs.is_open()) {
    throw runtime_error("Cannot open DEF file: " + def_file);
  }

  string line;
  bool found_die_area = false;
  bool in_components = false;
  int num_components = 0;
  int component_count = 0;
  bool in_nets = false;
  int num_nets = 0;
  int net_count = 0;
  bool in_pins = false;
  int num_pins = 0;
  int pin_count = 0;

  while (getline(ifs, line)) {

    if (!found_die_area && line.find("DIEAREA") != string::npos) {
      vector<string> tokens = this->splitLineBySpace(line);
      this->die_area_x_min = stoll(tokens[2]);
      this->die_area_y_min = stoll(tokens[3]);
      this->die_area_x_max = stoll(tokens[6]);
      this->die_area_y_max = stoll(tokens[7]);
      found_die_area = true;
    }

    else if (line.find("ROW ") == 0) {
      // ROW name site_name x y orientation DO count BY 1 STEP x_step y_step
      vector<string> tokens = this->splitLineBySpace(line);
      string row_name = tokens[1];
      string site_name = tokens[2];
      int64_t x = stoll(tokens[3]);
      int64_t y = stoll(tokens[4]);
      string orientation = tokens[5];

      auto site = this->site_map.find(site_name);
      if (site != this->site_map.end()) {
        int64_t count = stoll(tokens[7]);
        int64_t step_x = stoll(tokens[11]);
        int64_t width = (count - 1) * step_x + site->second->width;
        int64_t height = site->second->height;

        int64_t site_width = site->second->width;
        if (site_width <= 0)
          site_width = step_x;
        this->row_site_width[row_name] = site_width;
        // Store site-to-site distance (STEP from DEF) in Row struct
        this->row_map.emplace(row_name,
                              make_unique<Row>(row_name, x, y, orientation,
                                               width, height, step_x));

      } else {
        throw runtime_error("site " + site->first + " not found !");
      }
    }

    else if (line.find("COMPONENTS") == 0) {
      vector<string> tokens = this->splitLineBySpace(line);
      if (tokens.size() >= 2) {
        num_components = stoi(tokens[1]);
        in_components = true;
      }
    }

    // === process components info ===
    else if (in_components && num_components > 0) {

      // parse instance
      if (line.find("- ") != string::npos) {
        vector<string> tokens = this->splitLineBySpace(line);
        string instance_name = tokens[1];
        string macro_name = tokens[2];

        auto instance = make_unique<Instance>();
        instance->name = instance_name;
        instance->macro_name = macro_name;

        // public3.def format：
        // - inst8396 MEM2 + FIXED ( 2700340 60160 ) FS
        if (line.find("+ PLACED") != string::npos) {
          instance->x = stoll(tokens[6]);
          instance->y = stoll(tokens[7]);
          instance->orientation = tokens[9];
          instance->is_fixed = false;
        } else if (line.find("+ FIXED") != string::npos) {
          instance->x = stoll(tokens[6]);
          instance->y = stoll(tokens[7]);
          instance->orientation = tokens[9];
          instance->is_fixed = true;
        }

        // parse components
        if (getline(ifs, line)) {

          if (line.find("+ PLACED") != string::npos) {
            vector<string> fixed_tokens = this->splitLineBySpace(line);
            instance->x = stoll(fixed_tokens[3]);
            instance->y = stoll(fixed_tokens[4]);
            instance->orientation = fixed_tokens[6];
            instance->is_fixed = false;
          } else if (line.find("+ FIXED") != string::npos) {
            vector<string> fixed_tokens = this->splitLineBySpace(line);
            instance->x = stoll(fixed_tokens[3]);
            instance->y = stoll(fixed_tokens[4]);
            instance->orientation = fixed_tokens[6];
            instance->is_fixed = true;
          }
        }

        this->instance_map[instance_name] = std::move(instance);
        component_count++;
      }

      if (component_count >= num_components) {
        in_components = false;
      }
    }

    // parse PINS
    else if (line.find("PINS") == 0) {
      vector<string> tokens = this->splitLineBySpace(line);
      num_pins = stoi(tokens[1]);
      if (num_pins > 0) {
        in_pins = true;
        pin_count = 0;
      }
    }

    else if (in_pins && num_pins > 0) {

      // get pin name
      if (line.find("-") != string::npos) {
        vector<string> tokens = this->splitLineBySpace(line);
        string pin_name = tokens[1];
        auto io_pad = make_unique<IOPin>();
        io_pad->name = pin_name;

        while (getline(ifs, line)) {
          // get pin position
          if (line.find("+ PLACED") != string::npos) {
            vector<string> tokens = this->splitLineBySpace(line);
            io_pad->center_x = stoll(tokens[3]);
            io_pad->center_y = stoll(tokens[4]);
            this->pin_map[pin_name] = std::move(io_pad);
            pin_count++;
            break;
          }
        }
      }

      if (pin_count >= num_pins) {
        in_pins = false;
      }

    }

    // parse NETS
    else if (line.find("NETS") == 0) {
      vector<string> tokens = this->splitLineBySpace(line);
      if (tokens.size() >= 2) {
        num_nets = stoi(tokens[1]);
        in_nets = true;
      }
    }
    // === process Nets Info ===
    else if (in_nets && num_nets > 0) {

      if (line.find("-") == 0) {

        vector<string> tokens = this->splitLineBySpace(line);
        string net_name = tokens[1];
        auto net = make_unique<Net>(net_name);

        // read connections until encounter ";"
        while (getline(ifs, line)) {

          if (line.find(";") != string::npos) {
            break;
          }

          vector<pair<string, string>> connections =
              this->parseConnections(line);
          for (auto pair : connections) {
            // add connection to net
            net->connections.push_back(
                make_unique<NetConnection>(pair.first, pair.second));
          }
        }

        // construct adjacency list (optimized: collect instance pins first)
        vector<string> instance_pins;
        instance_pins.reserve(net->connections.size());
        for (const auto &conn : net->connections) {
          if (conn->type == NetConnection::Type::INSTANCE_PIN) {
            instance_pins.push_back(conn->instance_name);
          }
        }

        // Build adjacency list (O(n²) but more cache-friendly)
        for (size_t i = 0; i < instance_pins.size(); i++) {
          for (size_t j = i + 1; j < instance_pins.size(); j++) {
            this->adj_list[instance_pins[i]].insert(instance_pins[j]);
            this->adj_list[instance_pins[j]].insert(instance_pins[i]);
          }
        }

        this->net_map[net_name] = std::move(net);
        net_count++;
      }

      if (net_count >= num_nets) {
        in_nets = false;
      }
    }
  }

  ifs.close();
}

void DetailPlacer::buildRowNeighbors() {

  vector<Row *> rows;
  rows.reserve(row_map.size());

  for (auto &[_, row_ptr] : row_map) {
    rows.push_back(row_ptr.get());
  }

  sort(rows.begin(), rows.end(), [](Row *a, Row *b) {
    if (a->y != b->y)
      return a->y < b->y;
    if (a->x != b->x)
      return a->x < b->x;
    return a->name < b->name;
  });

  for (size_t i = 0; i < rows.size(); ++i) {
    Row *current = rows[i];
    current->down_row = (i == 0) ? "" : rows[i - 1]->name;
    current->up_row = (i + 1 < rows.size()) ? rows[i + 1]->name : "";
  }
}

void DetailPlacer::writeDEF(string &in_def, string &out_def) {

  // Use dynamic allocation for large buffers to avoid stack overflow
  constexpr size_t BUFFER_SIZE = 2 * 1024 * 1024; // 2MB buffer
  vector<char> in_buffer(BUFFER_SIZE);
  vector<char> out_buffer(BUFFER_SIZE);

  ifstream ifs(in_def);
  ofstream ofs(out_def);

  ifs.rdbuf()->pubsetbuf(in_buffer.data(), BUFFER_SIZE);
  ofs.rdbuf()->pubsetbuf(out_buffer.data(), BUFFER_SIZE);

  if (!ifs.is_open()) {
    throw runtime_error("Cannot open input DEF file: " + in_def);
  }
  if (!ofs.is_open()) {
    throw runtime_error("Cannot open output DEF file: " + out_def);
  }

  string line;
  bool in_component = false;
  bool components_written = false;
  int num_components = 0;
  int component_count = 0;

  while (getline(ifs, line)) {

    if (line.find("COMPONENTS") == 0) {
      in_component = true;
      vector<string> tokens = splitLineBySpace(line);
      num_components = stoi(tokens[1]);
      ofs << line << endl;
      components_written = false;
      component_count = 0;
      continue;
    }

    if (in_component && !components_written) {

      if (line.find("-") != string::npos) {

        vector<string> tokens = splitLineBySpace(line);
        string instance_name = tokens[1];
        string macro_name = tokens[2];
        Instance *inst = instance_map[instance_name].get();

        // Build output string efficiently with reserve
        string comp_line;
        comp_line.reserve(128); // Pre-allocate typical size
        comp_line = "  - " + instance_name + " " + macro_name + "\n";
        if (inst->is_fixed) {
          comp_line += "    + FIXED ( ";
        } else {
          comp_line += "    + PLACED ( ";
        }
        comp_line += to_string(inst->x) + " " + to_string(inst->y) + " ) " +
                     inst->orientation + " ;\n";
        ofs << comp_line;

        component_count++;
        getline(ifs, line);
      }

      if (component_count >= num_components) {
        components_written = false;
        in_component = false;
      }
    }
    // Not in COMPONENTS section
    else {
      ofs << line << endl;
    }
  }

  ifs.close();
  ofs.close();
}

int64_t DetailPlacer::calculateNetHPWL(Net *net) {
  auto it = net_hpwl_cache.find(net->name);
  return it->second;
}

pair<int64_t, int64_t> DetailPlacer::getInstancePositionWithOverrides(
    const string &inst_name,
    const unordered_map<string, pair<int64_t, int64_t>> &overrides) const {

  auto override_it = overrides.find(inst_name);
  if (override_it != overrides.end()) {
    return override_it->second;
  }

  auto inst_it = instance_map.find(inst_name);
  if (inst_it == instance_map.end()) {
    return {0, 0};
  }

  Instance *inst = inst_it->second.get();
  return {inst->x, inst->y};
}

int64_t DetailPlacer::calculateSwapHPWLWithOverrides(
    const string &inst1, const string &inst2,
    const unordered_map<string, pair<int64_t, int64_t>> &overrides) const {

  int64_t local_hpwl = 0;
  unordered_set<string> related_nets;

  auto nets1_it = inst_to_nets.find(inst1);
  if (nets1_it != inst_to_nets.end()) {
    related_nets.insert(nets1_it->second.begin(), nets1_it->second.end());
  }

  auto nets2_it = inst_to_nets.find(inst2);
  if (nets2_it != inst_to_nets.end()) {
    related_nets.insert(nets2_it->second.begin(), nets2_it->second.end());
  }

  for (const auto &net_name : related_nets) {
    auto net_it = net_map.find(net_name);
    if (net_it == net_map.end())
      continue;
    local_hpwl += calcNetHPWLWithOverrides(net_it->first, overrides);
  }

  return local_hpwl;
}

int64_t DetailPlacer::calculateCellWLWithOverrides(
    const string &cell_name,
    const unordered_map<string, pair<int64_t, int64_t>> &overrides) const {

  int64_t total_wl = 0;

  auto nets_it = inst_to_nets.find(cell_name);
  if (nets_it == inst_to_nets.end())
    return 0;

  for (const auto &net_name : nets_it->second) {
    auto net_it = net_map.find(net_name);
    if (net_it == net_map.end())
      continue;
    total_wl += calcNetHPWLWithOverrides(net_it->first, overrides);
  }

  return total_wl;
}

int64_t DetailPlacer::calculateHPWL() {

  int64_t total_hpwl = 0;
  for (auto &pair : net_hpwl_cache) {
    total_hpwl += pair.second;
  }
  return total_hpwl;
}

string DetailPlacer::formatNumber(int64_t num) {
  string str = to_string(num);
  string result = "";
  int count = 0;

  // 從右到左遍歷，每三位加一個逗號
  for (int i = str.length() - 1; i >= 0; i--) {
    if (count == 3) {
      result = "," + result;
      count = 0;
    }
    result = str[i] + result;
    count++;
  }

  return result;
}

vector<vector<string>> DetailPlacer::partitionIndependentRows() {

  IndependentSet disjoint_set(this->row_map);
  unordered_map<string, unordered_set<string>> conflict_sets;
  conflict_sets.reserve(row_map.size());

  for (auto &[net_name, net_ptr] : this->net_map) {

    unordered_set<string> connected_rows;

    for (auto &conn : net_ptr->connections) {
      if (conn->type == NetConnection::Type::INSTANCE_PIN) {
        auto it = inst_to_row.find(conn->instance_name);
        if (it != inst_to_row.end()) {
          connected_rows.insert(it->second);
        }
      }
    }

    if (connected_rows.empty())
      continue;

    vector<string> row_list(connected_rows.begin(), connected_rows.end());

    for (size_t i = 0; i < row_list.size(); ++i) {
      for (size_t j = i + 1; j < row_list.size(); ++j) {
        const string &a = row_list[i];
        const string &b = row_list[j];
        conflict_sets[a].insert(b);
        conflict_sets[b].insert(a);
      }
    }

    // union all connected rows
    if (row_list.size() > 1) {
      const string &first = row_list.front();
      for (size_t idx = 1; idx < row_list.size(); ++idx) {
        disjoint_set.Union(first, row_list[idx]);
      }
    }
  }

  row_conflict_graph.clear();
  row_conflict_graph.reserve(row_map.size());
  for (auto &[row_name, _] : row_map) {
    auto conflict_it = conflict_sets.find(row_name);
    vector<string> &neighbors = row_conflict_graph[row_name];
    if (conflict_it != conflict_sets.end()) {
      neighbors.assign(conflict_it->second.begin(), conflict_it->second.end());
    } else {
      neighbors.clear();
    }
  }

  return disjoint_set.getIndependentSet();
}

int64_t DetailPlacer::calculateSwapHPWL(const string &inst1,
                                        const string &inst2) {

  int64_t local_hpwl = 0;
  unordered_set<string> related_nets(inst_to_nets[inst1].begin(),
                                     inst_to_nets[inst1].end());
  related_nets.insert(inst_to_nets[inst2].begin(), inst_to_nets[inst2].end());

  for (auto net_name : related_nets) {
    local_hpwl += calculateNetHPWL(net_map[net_name].get());
  }

  return local_hpwl;
}

bool DetailPlacer::legalizedPermutationHPWL(
    Row *row, const vector<string> &window_cells, int64_t left_limit,
    int64_t right_limit, int64_t &baseline_hpwl, int64_t &best_hpwl,
    vector<string> &best_order,
    unordered_map<string, pair<int64_t, int64_t>> &best_overrides) {

  baseline_hpwl = 0;
  best_hpwl = LLONG_MAX;
  best_order.clear();
  best_overrides.clear();

  if (!row || window_cells.empty())
    return false;

  const size_t window_size = window_cells.size();
  const string &row_name = row->name;

  vector<Instance *> inst_ptrs(window_size, nullptr);
  vector<int64_t> widths(window_size, 0);
  vector<int64_t> heights(window_size, 0);

  int64_t total_width = 0;
  for (size_t i = 0; i < window_size; ++i) {
    const string &cell_name = window_cells[i];
    auto inst_it = instance_map.find(cell_name);
    if (inst_it == instance_map.end())
      return false;
    Instance *inst = inst_it->second.get();
    if (inst->is_fixed)
      return false;
    auto macro_it = macro_map.find(inst->macro_name);
    if (macro_it == macro_map.end())
      return false;
    inst_ptrs[i] = inst;
    MACRO *macro = macro_it->second.get();
    widths[i] = macro->width;
    heights[i] = macro->height;
    total_width += widths[i];
  }

  if (left_limit + total_width > right_limit)
    return false;

  unordered_set<string> affected_nets;
  for (const string &cell_name : window_cells) {
    auto nets_it = inst_to_nets.find(cell_name);
    if (nets_it == inst_to_nets.end())
      continue;
    for (const string &net_name : nets_it->second) {
      affected_nets.insert(net_name);
    }
  }

  for (const string &net_name : affected_nets) {
    auto net_it = net_map.find(net_name);
    if (net_it == net_map.end())
      continue;
    baseline_hpwl += calculateNetHPWL(net_it->second.get());
  }

  best_hpwl = baseline_hpwl;
  best_order = window_cells;
  for (size_t i = 0; i < window_size; ++i) {
    best_overrides[window_cells[i]] = {inst_ptrs[i]->x, inst_ptrs[i]->y};
  }

  vector<int> order(window_size);
  std::iota(order.begin(), order.end(), 0);

  vector<Instance *> row_other_insts;
  vector<int64_t> row_other_widths;
  const vector<string> &row_cells = inst_in_row[row_name];
  for (const string &name : row_cells) {
    if (std::find(window_cells.begin(), window_cells.end(), name) !=
        window_cells.end())
      continue;
    auto inst_it = instance_map.find(name);
    if (inst_it == instance_map.end())
      continue;
    Instance *inst = inst_it->second.get();
    auto macro_it = macro_map.find(inst->macro_name);
    if (macro_it == macro_map.end())
      continue;
    row_other_insts.push_back(inst);
    row_other_widths.push_back(macro_it->second->width);
  }

  const vector<const FixedMacroBBox *> *row_macros = nullptr;
  auto row_macro_it = row_fixed_macros.find(row_name);
  if (row_macro_it != row_fixed_macros.end()) {
    row_macros = &row_macro_it->second;
  }

  array<pair<int64_t, int64_t>, 8> placement_buffer{};
  bool improved = false;

  int64_t original_group_left =
      inst_ptrs.empty() ? left_limit : inst_ptrs.front()->x;
  int64_t original_group_right =
      inst_ptrs.empty() ? left_limit
                        : inst_ptrs.back()->x + widths[window_size - 1];

  do {
    bool legal = true;

    int64_t group_left = max(left_limit, original_group_left);
    int64_t group_right = min(right_limit, original_group_right);

    int64_t segment_space = group_right - group_left;

    // adopt even distribution
    if (segment_space < total_width) {
      legal = false;
    } else {
      int64_t slack = segment_space - total_width;
      int gaps = static_cast<int>(window_size) - 1;
      int64_t base_gap = slack / gaps;
      int64_t remainder = slack % gaps;
      int64_t cursor = group_left;

      for (size_t pos = 0; pos < window_size; ++pos) {
        int cell_idx = order[pos];
        placement_buffer[pos] = {cursor, row->y};
        cursor += widths[cell_idx];
        if (pos + 1 < window_size) {
          int64_t gap = base_gap;
          if (remainder > 0) {
            gap += 1;
            --remainder;
          }
          cursor += gap;
        }
      }
    }

    if (!legal)
      continue;

    for (size_t pos = 0; pos < window_size && legal; ++pos) {
      int cell_idx = order[pos];
      int64_t cell_x = placement_buffer[pos].first;
      int64_t cell_width = widths[cell_idx];
      int64_t cell_x_end = cell_x + cell_width;
      int64_t cell_y = inst_ptrs[cell_idx]->y;
      int64_t cell_y_end = cell_y + heights[cell_idx];

      if (cell_x < left_limit || cell_x_end > right_limit) {
        legal = false;
        break;
      }

      for (size_t i = 0; i < row_other_insts.size(); ++i) {
        Instance *other = row_other_insts[i];
        int64_t other_x = other->x;
        int64_t other_end = other_x + row_other_widths[i];
        if (!(cell_x_end <= other_x || cell_x >= other_end)) {
          legal = false;
          break;
        }
      }

      if (!legal)
        break;

      if (row_macros) {
        for (const FixedMacroBBox *macro_bbox : *row_macros) {
          bool separated_x = (cell_x_end <= macro_bbox->x_min) ||
                             (cell_x >= macro_bbox->x_max);
          bool separated_y = (cell_y_end <= macro_bbox->y_min) ||
                             (cell_y >= macro_bbox->y_max);
          if (!(separated_x || separated_y)) {
            legal = false;
            break;
          }
        }
      }
    }

    if (!legal)
      continue;

    unordered_map<string, pair<int64_t, int64_t>> overrides;
    overrides.reserve(window_size);
    for (size_t pos = 0; pos < window_size; ++pos) {
      int cell_idx = order[pos];
      overrides[window_cells[cell_idx]] = placement_buffer[pos];
    }

    int64_t perm_hpwl = 0;
    for (const string &net_name : affected_nets) {
      perm_hpwl += calcNetHPWLWithOverrides(net_name, overrides);
    }

    if (perm_hpwl < best_hpwl) {
      best_hpwl = perm_hpwl;
      best_order.clear();
      for (int idx : order) {
        best_order.push_back(window_cells[idx]);
      }
      best_overrides = overrides;
      if (perm_hpwl < baseline_hpwl)
        improved = true;
    }

  } while (std::next_permutation(order.begin(), order.end()));

  return improved;
}

bool DetailPlacer::dpPlaceRow(Row *row, vector<string> &cells) {

  const size_t n = cells.size();
  if (n <= 1)
    return false;

  const size_t DP_MAX_SEGMENT = 12;

  auto run_segment = [this, row](const vector<string> &segment_cells,
                                 int64_t left_limit, int64_t right_limit) {
    const size_t seg_n = segment_cells.size();
    if (seg_n <= 1)
      return false;

    vector<Instance *> inst_ptrs(seg_n, nullptr);
    vector<int64_t> widths(seg_n);
    vector<int64_t> heights(seg_n);
    vector<int64_t> orig_x(seg_n);
    vector<int64_t> orig_y(seg_n);
    int64_t total_width = 0;
    unordered_map<string, pair<int64_t, int64_t>> base_overrides;

    for (size_t i = 0; i < seg_n; ++i) {
      Instance *inst = instance_map[segment_cells[i]].get();
      if (!inst || inst->is_fixed)
        return false;
      auto macro_it = macro_map.find(inst->macro_name);
      if (macro_it == macro_map.end())
        return false;
      MACRO *macro = macro_it->second.get();
      inst_ptrs[i] = inst;
      widths[i] = macro->width;
      heights[i] = macro->height;
      orig_x[i] = inst->x;
      orig_y[i] = inst->y;
      total_width += widths[i];
      base_overrides[segment_cells[i]] = {orig_x[i], orig_y[i]};
    }

    int64_t slack = (right_limit - left_limit) - total_width;
    if (slack < 0)
      return false;

    vector<int64_t> prefix_width(seg_n + 1, 0);
    for (size_t i = 0; i < seg_n; ++i)
      prefix_width[i + 1] = prefix_width[i] + widths[i];

    vector<string> affected_nets;
    for (const string &cell_name : segment_cells) {
      auto nets_it = inst_to_nets.find(cell_name);
      if (nets_it == inst_to_nets.end())
        continue;
      for (const string &net_name : nets_it->second) {
        if (std::find(affected_nets.begin(), affected_nets.end(), net_name) ==
            affected_nets.end()) {
          affected_nets.push_back(net_name);
        }
      }
    }

    // [Optimization] Pre-compute static bounding box for affected nets
    struct NetStaticInfo {
      int64_t min_x = INT_MAX, max_x = INT_MIN;
      int64_t min_y = INT_MAX, max_y = INT_MIN;
      vector<int> connected_indices; // indices in segment_cells
    };

    vector<NetStaticInfo> net_info_vec;
    net_info_vec.reserve(affected_nets.size());

    // Build static info
    for (const string &net_name : affected_nets) {
      Net *net = net_map[net_name].get();
      NetStaticInfo info;

      for (auto &conn : net->connections) {
        bool is_in_segment = false;
        int seg_idx = -1;

        // Check if connection is in current segment
        // Optimization: segment is small (<=12), linear scan is fast
        for (size_t k = 0; k < seg_n; ++k) {
          if (segment_cells[k] == conn->instance_name) {
            is_in_segment = true;
            seg_idx = k;
            break;
          }
        }

        if (is_in_segment) {
          info.connected_indices.push_back(seg_idx);
        } else {
          // Static part: contributes to fixed bbox
          int64_t cx, cy;
          if (conn->type == NetConnection::Type::IO_PIN) {
            IOPin *pin = pin_map[conn->io_pin_name].get();
            cx = pin->center_x;
            cy = pin->center_y;
          } else {
            Instance *inst = instance_map[conn->instance_name].get();
            if (!inst)
              continue; // Should not happen
            cx = inst->x;
            cy = inst->y;
          }
          info.min_x = std::min(info.min_x, cx);
          info.max_x = std::max(info.max_x, cx);
          info.min_y = std::min(info.min_y, cy);
          info.max_y = std::max(info.max_y, cy);
        }
      }
      net_info_vec.push_back(info);
    }

    // Calculate baseline HPWL for early exit check
    int64_t baseline_hpwl = 0;
    {
      // Temporary map just for baseline calculation
      // We can reuse the static info structure logic but with original
      // positions
      for (size_t k = 0; k < net_info_vec.size(); ++k) {
        const auto &info = net_info_vec[k];
        int64_t lx = info.min_x;
        int64_t rx = info.max_x;
        int64_t ly = info.min_y;
        int64_t ry = info.max_y;

        bool valid = (lx != INT_MAX);

        for (int seg_idx : info.connected_indices) {
          int64_t cx = orig_x[seg_idx];
          int64_t cy = orig_y[seg_idx];
          if (!valid) {
            lx = rx = cx;
            ly = ry = cy;
            valid = true;
          } else {
            if (cx < lx)
              lx = cx;
            if (cx > rx)
              rx = cx;
            if (cy < ly)
              ly = cy;
            if (cy > ry)
              ry = cy;
          }
        }
        if (valid)
          baseline_hpwl += (rx - lx) + (ry - ly);
      }
    }

    // serve gcd of cells' width as base step unit
    int64_t unit = widths[0];
    for (size_t i = 1; i < seg_n; ++i)
      unit = gcdInt64(unit, widths[i]);
    if (unit <= 0)
      unit = 1;

    const int MAX_DP_SLOTS = 256;
    int64_t step = unit;
    int64_t approx = (slack + MAX_DP_SLOTS - 1) / MAX_DP_SLOTS;
    if (approx > step) {
      int64_t mul = (approx + unit - 1) / unit;
      step = mul * unit;
    }
    if (step <= 0)
      step = unit;

    int64_t num_slots = slack / step;
    if (num_slots == 0) {
      step = slack;
      num_slots = 1;
    }

    while (num_slots > MAX_DP_SLOTS) {
      step *= 2;
      num_slots = slack / step;
    }
    if (step <= 0)
      step = unit;

    const int64_t INF = std::numeric_limits<int64_t>::max() / 4;

    // prev[s] means previous i-1 cells have used s slack steps
    // curr[s] means temporary record of cell i
    vector<int64_t> prev(num_slots + 1, INF), curr(num_slots + 1, INF);

    vector<int> back_ptr(seg_n * (num_slots + 1), -1);

    vector<int64_t> pos_cache(seg_n * (num_slots + 1), 0);

    prev[0] = baseline_hpwl;

    if (seg_n > 0 && slack == 0) {
      // ... (keep existing slack==0 optimization) ...
      bool changed = false;
      unordered_map<string, pair<int64_t, int64_t>> old_positions;
      unordered_set<string> moved;
      for (size_t i = 0; i < seg_n; ++i) {
        Instance *inst = inst_ptrs[i];
        int64_t new_x = left_limit + prefix_width[i];
        int64_t aligned_x = snapToSite(row, new_x, widths[i], false);
        if (inst->x != aligned_x || inst->y != row->y) {
          old_positions.emplace(inst->name,
                                pair<int64_t, int64_t>{inst->x, inst->y});
          inst->x = aligned_x;
          inst->y = row->y;
          moved.insert(inst->name);
          changed = true;
        }
      }
      if (changed) {
        markRowDirty(row->name);
        updateNetBoundingBoxesAfterMove(old_positions, moved);
      }
      return changed;
    }

    // Temporary buffer to hold current positions of 0..i for HPWL calculation
    vector<int64_t> temp_x_positions(seg_n);

    for (size_t i = 0; i < seg_n; ++i) {
      std::fill(curr.begin(), curr.end(), INF);

      // Optimization: Limit slack search range if possible, but full search is
      // safer

      for (int s = 0; s <= num_slots; ++s) {
        if (prev[s] == INF)
          continue;

        // Current cell i attempts to use delta slack
        for (int delta = 0; delta <= num_slots - s; ++delta) {
          int s2 = s + delta;
          int64_t slack_used2 = s2 * step;
          int64_t x = left_limit + prefix_width[i] + slack_used2;

          if (x + widths[i] > right_limit)
            break;

          // Reconstruct positions for 0...i
          // Cell i is at x
          temp_x_positions[i] = x;

          // Backtrack to find positions of 0...i-1
          int curr_s = s;
          for (int k = (int)i - 1; k >= 0; --k) {
            int prev_idx = k * (num_slots + 1) + curr_s;
            temp_x_positions[k] = pos_cache[prev_idx];
            curr_s = back_ptr[prev_idx]; // Move to previous state's slack
          }

          int64_t hpwl_total = 0;

          // Calculate HPWL for all affected nets
          for (const auto &net_info : net_info_vec) {
            int64_t lx = net_info.min_x;
            int64_t rx = net_info.max_x;
            int64_t ly = net_info.min_y;
            int64_t ry = net_info.max_y;

            bool valid_net = (lx != INT_MAX); // If net has static pins

            // Add dynamic pins from segment cells
            for (int seg_idx : net_info.connected_indices) {
              int64_t cx, cy;
              if (seg_idx <= (int)i) {
                // Cell is in current DP window (0...i) -> use new position
                cx = temp_x_positions[seg_idx];
                cy = row->y;
              } else {
                // Cell is in future (i+1...n) -> use original position
                cx = orig_x[seg_idx];
                cy = orig_y[seg_idx];
              }

              if (!valid_net) {
                lx = rx = cx;
                ly = ry = cy;
                valid_net = true;
              } else {
                if (cx < lx)
                  lx = cx;
                if (cx > rx)
                  rx = cx;
                if (cy < ly)
                  ly = cy;
                if (cy > ry)
                  ry = cy;
              }
            }

            if (valid_net) {
              hpwl_total += (rx - lx) + (ry - ly);
            }
          }

          if (hpwl_total < curr[s2]) {
            curr[s2] = hpwl_total;
            back_ptr[i * (num_slots + 1) + s2] = s;
            pos_cache[i * (num_slots + 1) + s2] = x;
          }
        }
      }
      prev.swap(curr);
    }

    int best_slot = -1;
    int64_t best_cost = INF;
    for (int s = 0; s <= num_slots; ++s) {
      if (prev[s] < best_cost) {
        best_cost = prev[s];
        best_slot = s;
      }
    }
    if (best_slot == -1 || best_cost == INF)
      return false;

    if (best_cost >= baseline_hpwl)
      return false;

    vector<int64_t> best_positions(seg_n, 0);
    int slot = best_slot;
    for (int i = static_cast<int>(seg_n) - 1; i >= 0; --i) {
      int idx = i * (num_slots + 1) + slot;
      best_positions[i] = pos_cache[idx];
      slot = back_ptr[idx];
      if (slot < 0 && i > 0)
        return false;
    }

    unordered_map<string, pair<int64_t, int64_t>> old_positions;
    unordered_set<string> moved_cells;
    bool changed = false;
    for (size_t i = 0; i < seg_n; ++i) {
      Instance *inst = inst_ptrs[i];
      int64_t aligned_x = snapToSite(row, best_positions[i], widths[i], false);
      if (inst->x != aligned_x || inst->y != row->y) {
        old_positions.emplace(inst->name,
                              pair<int64_t, int64_t>{inst->x, inst->y});
        inst->x = aligned_x;
        inst->y = row->y;
        moved_cells.insert(inst->name);
        changed = true;
      }
    }

    if (changed) {
      markRowDirty(row->name);
      updateNetBoundingBoxesAfterMove(old_positions, moved_cells);
    }

    return true;
  };

  vector<string> ordered_cells = cells;
  auto cmpByX = [this](const string &a, const string &b) {
    return instance_map[a]->x < instance_map[b]->x;
  };

  // 大多數情況下 row 內 cell 位置已趨近有序，
  // 先檢查是否已經排序好，避免每次都 O(N log N) 排序。
  if (!std::is_sorted(ordered_cells.begin(), ordered_cells.end(), cmpByX)) {
    std::sort(ordered_cells.begin(), ordered_cells.end(), cmpByX);
  }

  bool overall_changed = false;
  size_t start = 0;
  while (start < ordered_cells.size()) {
    size_t end = min(start + DP_MAX_SEGMENT, ordered_cells.size());

    int64_t left_limit =
        (start == 0)
            ? row->x
            : instance_map[ordered_cells[start - 1]]->x +
                  macro_map[instance_map[ordered_cells[start - 1]]->macro_name]
                      ->width;
    int64_t right_limit = (end == ordered_cells.size())
                              ? row->x + row->width
                              : instance_map[ordered_cells[end]]->x;

    vector<string> segment_cells(ordered_cells.begin() + start,
                                 ordered_cells.begin() + end);
    bool seg_changed = run_segment(segment_cells, left_limit, right_limit);
    overall_changed = overall_changed || seg_changed;

    if (seg_changed) {
      sort(ordered_cells.begin(), ordered_cells.end(), cmpByX);
    }

    start = end;
  }

  if (overall_changed) {
    sort(ordered_cells.begin(), ordered_cells.end(), cmpByX);
    cells = ordered_cells;
  }

  return overall_changed;
}

bool DetailPlacer::greedyLegalizeRow(const string &row_name) {

  auto row_it = row_map.find(row_name);
  if (row_it == row_map.end())
    return false;

  Row *row = row_it->second.get();
  auto insts_it = inst_in_row.find(row_name);
  if (insts_it == inst_in_row.end())
    return false;

  vector<string> &cells = insts_it->second;
  if (cells.size() <= 1)
    return false;

  sort(cells.begin(), cells.end(), [this](const string &a, const string &b) {
    return instance_map[a]->x < instance_map[b]->x;
  });

  unordered_map<string, pair<int64_t, int64_t>> old_positions;
  unordered_set<string> moved_cells;
  int64_t cursor = row->x;

  vector<pair<int64_t, int64_t>> blocked_intervals;
  auto macro_it = row_fixed_macros.find(row_name);
  if (macro_it != row_fixed_macros.end()) {
    blocked_intervals.reserve(macro_it->second.size());
    for (const FixedMacroBBox *macro_bbox : macro_it->second) {
      int64_t start = max(row->x, macro_bbox->x_min);
      int64_t end = min(row->x + row->width, macro_bbox->x_max);
      if (start < end)
        blocked_intervals.emplace_back(start, end);
    }
    sort(blocked_intervals.begin(), blocked_intervals.end());
  }

  size_t macro_idx = 0;
  auto next_legal_position = [&](int64_t candidate, int64_t width) {
    while (macro_idx < blocked_intervals.size()) {
      int64_t start = blocked_intervals[macro_idx].first;
      int64_t end = blocked_intervals[macro_idx].second;
      if (candidate >= end) {
        ++macro_idx;
        continue;
      }
      if (candidate + width <= start) {
        break;
      }
      candidate = end;
      ++macro_idx;
    }
    return candidate;
  };

  vector<pair<Instance *, int64_t>> proposed_moves;
  proposed_moves.reserve(cells.size());
  bool possible_overlap = false;

  for (const string &cell_name : cells) {
    Instance *inst = instance_map[cell_name].get();
    auto macro_it = macro_map.find(inst->macro_name);
    if (macro_it == macro_map.end())
      continue;

    int64_t width = macro_it->second->width;
    cursor = snapToSite(row, cursor, width, true);
    int64_t target_x = cursor;
    target_x = snapToSite(row, target_x, width, true);
    target_x = next_legal_position(target_x, width);
    target_x = snapToSite(row, target_x, width, true);
    if (target_x < cursor)
      target_x = cursor;

    int64_t max_x = row->x + row->width - width;
    if (target_x > max_x) {
      target_x = snapToSite(row, max_x, width, false);
      if (target_x > max_x)
        target_x = max_x;
    }
    if (target_x < row->x)
      target_x = row->x;

    // Check if this placement causes overlap with the previous cell
    // If target_x < cursor, we have an overlap.
    if (target_x < cursor) {
      possible_overlap = true;
    }

    proposed_moves.emplace_back(inst, target_x);
    cursor = target_x + width;
  }

  if (possible_overlap) {
    return false;
  }

  for (auto &move : proposed_moves) {
    Instance *inst = move.first;
    int64_t target_x = move.second;

    if (inst->x != target_x || inst->y != row->y ||
        inst->orientation != row->orientation) {
      old_positions.emplace(inst->name,
                            pair<int64_t, int64_t>{inst->x, inst->y});
      moved_cells.insert(inst->name);
      inst->x = target_x;
      inst->y = row->y;
      inst->orientation = row->orientation;
    }
  }

  if (moved_cells.empty())
    return false;

  markRowDirty(row_name);
  updateNetBoundingBoxesAfterMove(old_positions, moved_cells);
  return true;
}

void DetailPlacer::slidingWindowReorder(Row *row, vector<string> &instances) {

  // Skip if row has no instances or too few instances
  if (instances.empty() || instances.size() < 2) {
    return;
  }

  sort(instances.begin(), instances.end(),
       [this](const string &a, const string &b) {
         return instance_map[a]->x < instance_map[b]->x;
       });

  size_t step = WINDOW_SIZE / 2;
  for (size_t start = 0; start + WINDOW_SIZE <= instances.size();
       start += step) {

    size_t end = start + WINDOW_SIZE;

    vector<string> window_cells;
    window_cells.assign(instances.begin() + start, instances.begin() + end);

    int64_t left_limit =
        (start == 0)
            ? row->x
            : instance_map[instances[start - 1]]->x +
                  macro_map[instance_map[instances[start - 1]]->macro_name]
                      ->width;

    int64_t right_limit = (end >= instances.size())
                              ? row->x + row->width
                              : instance_map[instances[end]]->x;

    int64_t baseline_hpwl = 0;
    int64_t best_hpwl = LLONG_MAX;
    vector<string> best_order;
    unordered_map<string, pair<int64_t, int64_t>> best_overrides;

    bool window_improved = legalizedPermutationHPWL(
        row, window_cells, left_limit, right_limit, baseline_hpwl, best_hpwl,
        best_order, best_overrides);

    if (window_improved && best_hpwl < baseline_hpwl && !best_order.empty()) {

      unordered_map<string, pair<int64_t, int64_t>> old_positions;
      unordered_set<string> moved_cells;

      for (const auto &entry : best_overrides) {
        Instance *inst = instance_map[entry.first].get();
        old_positions.emplace(entry.first,
                              pair<int64_t, int64_t>{inst->x, inst->y});
      }

      for (size_t idx = 0; idx < window_cells.size(); ++idx) {
        instances[start + idx] = best_order[idx];
      }

      for (const auto &entry : best_overrides) {
        Instance *inst = instance_map[entry.first].get();
        auto row_ptr = row_map[inst_to_row[entry.first]].get();
        auto macro_it = macro_map.find(inst->macro_name);
        int64_t macro_width =
            (macro_it == macro_map.end()) ? 0 : macro_it->second->width;
        int64_t aligned_x =
            snapToSite(row_ptr, entry.second.first, macro_width, false);
        inst->x = aligned_x;
        inst->y = row_ptr ? row_ptr->y : entry.second.second;
        moved_cells.insert(entry.first);
      }

      updateNetBoundingBoxesAfterMove(old_positions, moved_cells);
    }
  }

  markRowDirty(row->name);
}

bool DetailPlacer::computeSwapAdjustedPositions(
    Row *row, Instance *left_after_swap, Instance *right_after_swap,
    int64_t left_pref_x, int64_t right_pref_x, int64_t left_limit,
    int64_t right_limit, int64_t &left_x, int64_t &right_x) {

  (void)row;

  auto left_macro_it = macro_map.find(left_after_swap->macro_name);
  auto right_macro_it = macro_map.find(right_after_swap->macro_name);
  if (left_macro_it == macro_map.end() || right_macro_it == macro_map.end()) {
    return false;
  }

  int64_t left_width = left_macro_it->second->width;
  int64_t right_width = right_macro_it->second->width;

  int64_t total_width = left_width + right_width;
  if (left_limit + total_width > right_limit) {
    return false;
  }

  int64_t min_start = left_limit;
  int64_t max_start = right_limit - total_width;

  if (min_start > max_start) {
    return false;
  }

  int64_t start = clampToRange(left_pref_x, min_start, max_start);

  int64_t right_pos = start + left_width;

  if (right_pos < right_pref_x) {
    int64_t shift = std::min(right_pref_x - right_pos, max_start - start);
    start += shift;
  } else if (right_pos > right_pref_x) {
    int64_t shift = std::min(right_pos - right_pref_x, start - min_start);
    start -= shift;
  }

  start = clampToRange(start, min_start, max_start);

  left_x = start;
  right_x = start + left_width;

  return right_x + right_width <= right_limit;
}

int64_t DetailPlacer::clampToRange(int64_t value, int64_t lower,
                                   int64_t upper) const {
  // return left limit
  if (lower > upper)
    return lower;
  if (value < lower)
    return lower;
  if (value > upper)
    return upper;
  return value;
}

bool DetailPlacer::isSiteAligned(const Row *row, int64_t x) const {
  if (!row)
    return true;
  // Use site-to-site distance (step) from Row struct
  int64_t site_step = row->site_step;
  if (site_step <= 0) {
    // Fallback to site_width if step not available
    auto width_it = row_site_width.find(row->name);
    if (width_it == row_site_width.end())
      return true;
    site_step = width_it->second;
    if (site_step <= 0)
      return true;
  }
  return ((x - row->x) % site_step) == 0;
}

int64_t DetailPlacer::snapToSite(const Row *row, int64_t x, int64_t cell_width,
                                 bool round_up) const {
  if (!row)
    return x;

  // Use site-to-site distance (step) from Row struct
  int64_t site_step = row->site_step;

  // Fallback to site_width if step not available
  if (site_step <= 0) {
    auto width_it = row_site_width.find(row->name);
    if (width_it == row_site_width.end())
      return x;
    site_step = width_it->second;
    if (site_step <= 0)
      return x;
  }

  int64_t row_left = row->x;
  int64_t row_width = row->width;
  if (row_width <= 0)
    return row_left;

  if (cell_width > row_width)
    cell_width = row_width;

  // Calculate max steps using site-to-site distance
  int64_t max_steps = (row_width - cell_width) / site_step;
  if (max_steps < 0)
    max_steps = 0;

  int64_t offset = x - row_left;
  if (offset < 0)
    offset = 0;
  int64_t steps = offset / site_step;
  if (round_up && (offset % site_step != 0))
    ++steps;
  if (steps > max_steps)
    steps = max_steps;

  int64_t snapped = row_left + steps * site_step;
  if (snapped < row_left)
    snapped = row_left;
  int64_t row_right = row_left + row_width - cell_width;
  if (snapped > row_right)
    snapped = row_right;

  return snapped;
}

void DetailPlacer::processRow(const string &row_name) {

  auto row_it = row_map.find(row_name);
  if (row_it == row_map.end())
    return;

  Row *row = row_it->second.get();

  vector<string> &cells = inst_in_row[row->name];

  this->slidingWindowReorder(row, cells);
  // this->dpPlaceRow(row, cells);
}

void DetailPlacer::concurrentLocalReordering() {

  auto start_time = chrono::steady_clock::now();

  vector<vector<string>> independent_set = this->partitionIndependentRows();

  auto buildColorLayers = [this](const vector<string> &rows) {
    vector<vector<string>> layers;
    if (rows.empty())
      return layers;

    unordered_map<string, size_t> index_map;
    index_map.reserve(rows.size());
    for (size_t i = 0; i < rows.size(); ++i) {
      index_map[rows[i]] = i;
    }

    vector<int> color(rows.size(), -1);
    vector<size_t> order(rows.size());
    iota(order.begin(), order.end(), 0);
    sort(order.begin(), order.end(), [&](size_t lhs, size_t rhs) {
      return row_conflict_graph[rows[lhs]].size() >
             row_conflict_graph[rows[rhs]].size();
    });

    vector<int> used_flags;
    int current_mark = 1;

    for (size_t ord_idx = 0; ord_idx < order.size(); ++ord_idx) {
      size_t row_idx = order[ord_idx];
      const string &row_name = rows[row_idx];
      const vector<string> &neighbors = row_conflict_graph[row_name];

      ++current_mark;
      for (const string &neighbor : neighbors) {
        auto neighbor_it = index_map.find(neighbor);
        if (neighbor_it == index_map.end())
          continue;
        int neighbor_color = color[neighbor_it->second];
        if (neighbor_color == -1)
          continue;
        if (used_flags.size() <= static_cast<size_t>(neighbor_color)) {
          used_flags.resize(neighbor_color + 1, 0);
        }
        used_flags[neighbor_color] = current_mark;
      }

      int assign_color = 0;
      while (true) {
        if (used_flags.size() <= static_cast<size_t>(assign_color)) {
          used_flags.resize(assign_color + 1, 0);
        }
        if (used_flags[assign_color] != current_mark)
          break;
        ++assign_color;
      }

      color[row_idx] = assign_color;
      if (layers.size() <= static_cast<size_t>(assign_color)) {
        layers.resize(assign_color + 1);
      }
      layers[assign_color].push_back(row_name);
    }

    return layers;
  };

  vector<vector<string>> color_layers;
  for (const auto &rows : independent_set) {
    auto layers = buildColorLayers(rows);
    if (layers.empty())
      continue;
    if (color_layers.size() < layers.size()) {
      color_layers.resize(layers.size());
    }
    for (size_t i = 0; i < layers.size(); ++i) {
      color_layers[i].insert(color_layers[i].end(), layers[i].begin(),
                             layers[i].end());
    }
  }

#ifdef _OPENMP
  for (size_t layer_idx = 0; layer_idx < color_layers.size(); ++layer_idx) {
#pragma omp parallel for schedule(dynamic)
    for (int row_idx = 0;
         row_idx < static_cast<int>(color_layers[layer_idx].size());
         ++row_idx) {
      const string &row_name = color_layers[layer_idx][row_idx];
      this->processRow(row_name);
    }
  }
#else
  for (const auto &layer : color_layers) {
    for (const string &row_name : layer) {
      this->processRow(row_name);
    }
  }
#endif

  auto end_time = chrono::steady_clock::now();
  auto elapsed_ms =
      chrono::duration_cast<chrono::milliseconds>(end_time - start_time)
          .count();
  cout << "[Timing] Local reordering took " << elapsed_ms << " ms" << endl;
}

vector<string> DetailPlacer::findMaximalIndependentSet(int MAX_SIZE) {

  vector<string> vertices;
  vertices.reserve(instance_map.size());

  for (auto &[name, ptr] : instance_map)
    if (!ptr->is_fixed)
      vertices.push_back(name);

  // Shuffle indices randomly
  mt19937 gen(this->rng_seed);
  shuffle(vertices.begin(), vertices.end(), gen);

  unordered_set<string> ignore;
  vector<string> independent_set;

  MAX_SIZE = MAX_SIZE == 0 ? vertices.size() : MAX_SIZE;
  independent_set.reserve(min((size_t)MAX_SIZE, vertices.size()));

  // Pick one vertex, then remove all neighbors it connect,
  for (auto &v : vertices) {
    if (ignore.count(v))
      continue;
    independent_set.emplace_back(v);
    ignore.insert(v);
    ignore.insert(adj_list[v].begin(), adj_list[v].end());

    if (MAX_SIZE > 0 && independent_set.size() >= (size_t)MAX_SIZE) {
      break;
    }
  }

  return independent_set;
}

vector<vector<string>>
DetailPlacer::KMeansPartition(const vector<string> &independent_set,
                              int cluster_num, int target_set_size) {

  mt19937 gen(this->rng_seed);
  uniform_int_distribution<> dis(0, independent_set.size() - 1);

  vector<int> node2centers(independent_set.size());

  vector<int64_t> centers_x_copy(cluster_num);
  vector<int64_t> centers_y_copy(cluster_num);
  vector<int> partition_size(cluster_num, 0);
  vector<pair<int64_t, int64_t>> centers(cluster_num);
  vector<double> weights(cluster_num, 1.0);

  for (int i = 0; i < cluster_num; ++i) {
    // random select cell as initial center
    int node_idx = dis(gen);
    string cell_name = independent_set[node_idx];
    Instance *inst = instance_map[cell_name].get();
    centers[i].first = inst->x;
    centers[i].second = inst->y;
  }

  // 減少 KMeans 迭代次數以加速
  const int MAX_KMEANS_ITER = 1;
  for (int iter = 0; iter < MAX_KMEANS_ITER; ++iter) {

    for (size_t i = 0; i < independent_set.size(); ++i) {

      string cell_name = independent_set[i];
      Instance *inst = instance_map[cell_name].get();

      int nearest_center = -1;
      int64_t nearest_dis = LLONG_MAX;

      // find the nearest center
      for (int j = 0; j < cluster_num; ++j) {
        int64_t dis = (abs(inst->x - centers[j].first) +
                       abs(inst->y - centers[j].second)) *
                      weights[j];
        if (dis < nearest_dis) {
          nearest_dis = dis;
          nearest_center = j;
        }
      }

      node2centers[i] = nearest_center;
    }

    fill(centers_x_copy.begin(), centers_x_copy.end(), 0);
    fill(centers_y_copy.begin(), centers_y_copy.end(), 0);
    fill(partition_size.begin(), partition_size.end(), 0);

    // calculate new center position
    for (size_t i = 0; i < independent_set.size(); ++i) {

      string cell_name = independent_set[i];
      Instance *inst = instance_map[cell_name].get();
      int center = node2centers[i];
      partition_size[center] += 1;
      centers_x_copy[center] += inst->x;
      centers_y_copy[center] += inst->y;
    }

    for (int i = 0; i < cluster_num; ++i) {
      if (partition_size[i] > 0) {
        centers[i].first = centers_x_copy[i] / partition_size[i];
        centers[i].second = centers_y_copy[i] / partition_size[i];
      }
    }

    // update weight (by ABCDPlace paper)
    for (int i = 0; i < cluster_num; ++i) {
      if (partition_size[i] > target_set_size) {
        double ratio = (double)partition_size[i] / target_set_size;
        ratio = 1.0 + 0.5 * log(ratio);
        weights[i] = ratio;
      }
    }
  }

  vector<vector<string>> partitions(cluster_num);

  for (size_t i = 0; i < independent_set.size(); ++i) {
    int cluster = node2centers[i];
    partitions[cluster].emplace_back(independent_set[i]);
  }

  return partitions;
}

int64_t DetailPlacer::calculateCellWL(const string &cell_name) {

  // return summation of wire length that all nets connected to cell
  int64_t total_wl = 0;

  if (inst_to_nets.count(cell_name)) {
    for (const auto &net_name : inst_to_nets[cell_name]) {
      total_wl += calculateNetHPWL(net_map[net_name].get());
    }
  }

  return total_wl;
}

bool DetailPlacer::isPlacementLegal(Instance *inst, int64_t new_x, Row *row,
                                    const string &skip_a,
                                    const string &skip_b) {

  int64_t width = macro_map[inst->macro_name]->width;
  int64_t height = macro_map[inst->macro_name]->height;
  int64_t new_x_end = new_x + width;
  int64_t new_y = row->y;
  int64_t new_y_end = new_y + height;

  if (new_x < row->x || new_x + width > row->x + row->width)
    return false;

  if (row->y + height > row->y + row->height)
    return false;

  // 與同 row 其他 cell 是否重疊
  for (const string &other_cell : inst_in_row[row->name]) {
    if (other_cell == skip_a || other_cell == skip_b)
      continue;
    Instance *other_inst = instance_map[other_cell].get();
    int64_t other_x = other_inst->x;
    int64_t other_w = macro_map[other_inst->macro_name]->width;
    int64_t other_end = other_x + other_w;

    if (!(new_x_end <= other_x || new_x >= other_end))
      return false;
  }

  auto macro_it = row_fixed_macros.find(row->name);
  if (macro_it != row_fixed_macros.end()) {
    for (const FixedMacroBBox *macro_bbox : macro_it->second) {
      if (macro_bbox->inst_name == inst->name)
        continue;

      bool separated_x =
          (new_x_end <= macro_bbox->x_min) || (new_x >= macro_bbox->x_max);
      bool separated_y =
          (new_y_end <= macro_bbox->y_min) || (new_y >= macro_bbox->y_max);

      if (!(separated_x || separated_y))
        return false;
    }
  }

  return true;
}

bool DetailPlacer::isRowOverlapFree(const string &row_name) const {

  auto row_it = inst_in_row.find(row_name);
  if (row_it == inst_in_row.end())
    return true;

  vector<pair<int64_t, int64_t>> intervals;
  intervals.reserve(row_it->second.size());

  for (const string &inst_name : row_it->second) {
    auto inst_it = instance_map.find(inst_name);
    if (inst_it == instance_map.end())
      continue;
    Instance *inst = inst_it->second.get();
    auto macro_it = macro_map.find(inst->macro_name);
    if (macro_it == macro_map.end())
      continue;
    int64_t width = macro_it->second->width;
    intervals.emplace_back(inst->x, inst->x + width);
  }

  sort(intervals.begin(), intervals.end(),
       [](const pair<int64_t, int64_t> &a, const pair<int64_t, int64_t> &b) {
         if (a.first == b.first)
           return a.second < b.second;
         return a.first < b.first;
       });

  for (size_t i = 1; i < intervals.size(); ++i) {
    if (intervals[i].first < intervals[i - 1].second)
      return false;
  }

  auto macro_it = row_fixed_macros.find(row_name);
  if (macro_it != row_fixed_macros.end()) {
    for (const FixedMacroBBox *macro_bbox : macro_it->second) {
      int64_t macro_x_start = macro_bbox->x_min;
      int64_t macro_x_end = macro_bbox->x_max;
      for (const auto &[cell_start, cell_end] : intervals) {
        if (!(cell_end <= macro_x_start || macro_x_end <= cell_start))
          return false;
      }
    }
  }

  return true;
}

bool DetailPlacer::areRowsOverlapFree(const vector<string> &rows) const {
  unordered_set<string> unique_rows(rows.begin(), rows.end());
  for (const auto &row_name : unique_rows) {
    if (!row_name.empty() && !isRowOverlapFree(row_name)) {
      return false;
    }
  }
  return true;
}

int64_t DetailPlacer::getRowCurrentWidth(const string &row_name) const {
  auto cache_it = row_usage_cache.find(row_name);
  if (cache_it != row_usage_cache.end())
    return cache_it->second;
  return 0;
}

unordered_map<string, int64_t> DetailPlacer::buildRowDeltaForCandidate(
    const SwapCandidate &candidate,
    const unordered_map<string, string> &old_row_map) const {

  unordered_map<string, int64_t> row_delta;

  for (const auto &entry : candidate.override_rows) {
    const string &inst_name = entry.first;
    auto old_it = old_row_map.find(inst_name);
    if (old_it == old_row_map.end())
      continue;

    const string &old_row = old_it->second;
    const string &new_row = entry.second;
    if (old_row == new_row)
      continue;

    auto inst_it = instance_map.find(inst_name);
    if (inst_it == instance_map.end())
      continue;
    auto macro_it = macro_map.find(inst_it->second->macro_name);
    if (macro_it == macro_map.end())
      continue;

    int64_t width = macro_it->second->width;
    row_delta[old_row] -= width;
    row_delta[new_row] += width;
  }

  return row_delta;
}

bool DetailPlacer::wouldOverflowRows(
    const unordered_map<string, int64_t> &row_width_delta) const {

  if (row_width_delta.empty())
    return false;

  unordered_map<string, int64_t> usage_cache;

  for (const auto &entry : row_width_delta) {
    const string &row_name = entry.first;
    auto row_it = row_map.find(row_name);
    if (row_it == row_map.end())
      continue;

    int64_t usage;
    auto cache_it = usage_cache.find(row_name);
    if (cache_it == usage_cache.end()) {
      usage = getRowCurrentWidth(row_name);
      usage_cache.emplace(row_name, usage);
    } else {
      usage = cache_it->second;
    }

    int64_t new_usage = usage + entry.second;
    if (new_usage > row_it->second->width || new_usage < 0)
      return true;

    usage_cache[row_name] = new_usage;
  }

  return false;
}

bool DetailPlacer::canFlipOrientation(const string &macro_name,
                                      const string &current_orientation,
                                      const string &target_orientation) {

  if (current_orientation == target_orientation)
    return true;

  auto macro_it = macro_map.find(macro_name);
  if (macro_it == macro_map.end())
    return false;

  MACRO *macro = macro_it->second.get();

  if (macro->symmetry.empty())
    return false;

  bool has_x = macro->symmetry.find("X") != macro->symmetry.end();
  bool has_y = macro->symmetry.find("Y") != macro->symmetry.end();

  // Orientation 轉換規則：
  // N <-> FS: 需要 X symmetry（水平翻轉）
  // N <-> FN: 需要 Y symmetry（垂直翻轉）
  // N <-> S: 需要 X Y symmetry（水平+垂直翻轉）
  // FS <-> FN: 需要 Y symmetry（FS flip Y = FN）
  // FS <-> S: 需要 Y symmetry（FS flip Y = S）
  // FN <-> S: 需要 X symmetry（FN flip X = S）

  if ((current_orientation == "N" && target_orientation == "FS") ||
      (current_orientation == "FS" && target_orientation == "N")) {
    return has_x;
  }

  if ((current_orientation == "N" && target_orientation == "FN") ||
      (current_orientation == "FN" && target_orientation == "N")) {
    return has_y;
  }

  if ((current_orientation == "N" && target_orientation == "S") ||
      (current_orientation == "S" && target_orientation == "N")) {
    return has_x && has_y;
  }

  if ((current_orientation == "FS" && target_orientation == "FN") ||
      (current_orientation == "FN" && target_orientation == "FS")) {
    return has_y;
  }

  if ((current_orientation == "FS" && target_orientation == "S") ||
      (current_orientation == "S" && target_orientation == "FS")) {
    return has_y;
  }

  if ((current_orientation == "FN" && target_orientation == "S") ||
      (current_orientation == "S" && target_orientation == "FN")) {
    return has_x;
  }

  return false;
}

vector<vector<int64_t>>
DetailPlacer::buildCostMatrix(const vector<string> &cells) {

  size_t n = cells.size();

  // 限制分區大小，避免過大的成本矩陣
  const size_t MAX_PARTITION_SIZE = 200;
  if (n > MAX_PARTITION_SIZE) {
    // 只處理前 MAX_PARTITION_SIZE 個 cells
    n = MAX_PARTITION_SIZE;
  }

  vector<vector<int64_t>> cost(n, vector<int64_t>(n, INVALID));

  // 預先計算原始 HPWL，避免重複計算
  vector<int64_t> orig_wl(n, 0);
  for (size_t i = 0; i < n; i++) {
    Instance *inst_i = instance_map[cells[i]].get();
    if (!inst_i->is_fixed) {
      orig_wl[i] = calculateCellWL(inst_i->name);
    }
  }

  // construct cost matrix
  for (size_t i = 0; i < n; i++) {

    Instance *inst_i = instance_map[cells[i]].get();
    if (inst_i->is_fixed)
      continue;

    cost[i][i] = -orig_wl[i];

    for (size_t j = 0; j < n; j++) {

      if (i == j)
        continue;

      Instance *inst_j = instance_map[cells[j]].get();

      if (inst_j->is_fixed) {
        cost[i][j] = INVALID;
        continue;
      }

      string row_i_name = inst_to_row[inst_i->name];
      string row_j_name = inst_to_row[inst_j->name];

      Row *row_j = row_map[row_j_name].get();

      int64_t new_x_i = inst_j->x;
      int64_t new_y_i = row_j->y;

      // 早期終止：先檢查合法性，再計算 HPWL
      if (!canFlipOrientation(inst_i->macro_name, inst_i->orientation,
                              row_j->orientation) ||
          !isPlacementLegal(inst_i, new_x_i, row_j, inst_i->name,
                            inst_j->name)) {
        cost[i][j] = INVALID;
        continue;
      }

      unordered_map<string, pair<int64_t, int64_t>> overrides;
      overrides.reserve(1);
      overrides.emplace(inst_i->name, pair<int64_t, int64_t>{new_x_i, new_y_i});
      int64_t new_wl_i = calculateCellWLWithOverrides(inst_i->name, overrides);

      cost[i][j] = -new_wl_i;
    }
  }

  return cost;
}

int64_t DetailPlacer::initializeNetBoundingBoxes() {

  net_bbox_data.clear();
  net_hpwl_cache.clear();
  inst_to_nets.clear();

  if (nets_vec.empty()) {
    nets_vec.reserve(net_map.size());
    for (auto &[n, p] : net_map) {
      nets_vec.emplace_back(n, p.get());
    }
  }

  std::atomic<int64_t> total{0};

#pragma omp parallel
  {
    unordered_map<string, NetBBoxData> tl_bbox;
    unordered_map<string, int64_t> tl_hpwl;
    unordered_map<string, unordered_set<string>> tl_instnets;
    tl_bbox.reserve(128);
    tl_hpwl.reserve(128);
    tl_instnets.reserve(256);

#pragma omp for schedule(static, 1) nowait
    for (size_t idx = 0; idx < nets_vec.size(); ++idx) {
      const string &net_name = nets_vec[idx].first;
      Net *net = nets_vec[idx].second;

      NetBBoxData bbox;

      for (auto &conn : net->connections) {
        if (conn->type == NetConnection::Type::INSTANCE_PIN) {
          auto inst_it = instance_map.find(conn->instance_name);
          if (inst_it == instance_map.end())
            continue;
          Instance *inst = inst_it->second.get();
          int64_t x = inst->x;
          int64_t y = inst->y;
          bbox.x_counts[x] += 1;
          bbox.y_counts[y] += 1;
          tl_instnets[conn->instance_name].insert(net_name);
        } else if (conn->type == NetConnection::Type::IO_PIN) {
          auto pin_it = pin_map.find(conn->io_pin_name);
          if (pin_it == pin_map.end())
            continue;
          IOPin *pin = pin_it->second.get();
          bbox.x_counts[pin->center_x] += 1;
          bbox.y_counts[pin->center_y] += 1;
        }
      }

      int64_t hpwl = 0;
      if (!bbox.x_counts.empty() && !bbox.y_counts.empty()) {
        int64_t min_x = bbox.x_counts.begin()->first;
        int64_t max_x = bbox.x_counts.rbegin()->first;
        int64_t min_y = bbox.y_counts.begin()->first;
        int64_t max_y = bbox.y_counts.rbegin()->first;
        hpwl = (max_x - min_x) + (max_y - min_y);
      }

      tl_bbox.emplace(net_name, std::move(bbox));
      tl_hpwl.emplace(net_name, hpwl);
      total += hpwl;
    }

#pragma omp critical
    {
      net_bbox_data.insert(tl_bbox.begin(), tl_bbox.end());
      net_hpwl_cache.insert(tl_hpwl.begin(), tl_hpwl.end());
      for (auto &kv : tl_instnets) {
        inst_to_nets[kv.first].insert(kv.second.begin(), kv.second.end());
      }
    }
  }

  return total.load();
}

int64_t
DetailPlacer::findMinWithDelta(const std::map<int64_t, int> &counts,
                               const std::map<int64_t, int> &delta) const {

  int64_t candidate = std::numeric_limits<int64_t>::max();
  bool found = false;

  for (auto &kv : counts) {
    int64_t value = kv.first;
    int count = kv.second;
    auto delta_it = delta.find(value);
    if (delta_it != delta.end()) {
      count += delta_it->second;
    }
    if (count > 0) {
      candidate = value;
      found = true;
      break;
    }
  }

  for (auto &kv : delta) {
    if (counts.find(kv.first) != counts.end())
      continue;
    if (kv.second > 0 && (!found || kv.first < candidate)) {
      candidate = kv.first;
      found = true;
    }
  }

  if (!found) {
    return 0;
  }

  return candidate;
}

int64_t
DetailPlacer::findMaxWithDelta(const std::map<int64_t, int> &counts,
                               const std::map<int64_t, int> &delta) const {

  int64_t candidate = std::numeric_limits<int64_t>::min();
  bool found = false;

  for (auto it = counts.rbegin(); it != counts.rend(); ++it) {
    int64_t value = it->first;
    int count = it->second;
    auto delta_it = delta.find(value);
    if (delta_it != delta.end()) {
      count += delta_it->second;
    }
    if (count > 0) {
      candidate = value;
      found = true;
      break;
    }
  }

  for (auto &kv : delta) {
    if (counts.find(kv.first) != counts.end())
      continue;
    if (kv.second > 0 && (!found || kv.first > candidate)) {
      candidate = kv.first;
      found = true;
    }
  }

  if (!found) {
    return 0;
  }

  return candidate;
}

int64_t DetailPlacer::calcNetHPWLWithOverrides(
    const string &net_name,
    const unordered_map<string, pair<int64_t, int64_t>> &overrides) const {

  auto net_it = net_map.find(net_name);
  if (net_it == net_map.end()) {
    auto cache_it = net_hpwl_cache.find(net_name);
    return cache_it != net_hpwl_cache.end() ? cache_it->second : 0;
  }

  Net *net = net_it->second.get();

  auto axis_it = net_bbox_data.find(net_name);
  if (axis_it == net_bbox_data.end())
    return 0;

  const NetBBoxData &axis = axis_it->second;

  std::map<int64_t, int> delta_x;
  std::map<int64_t, int> delta_y;
  bool modified = false;

  for (const auto &entry : overrides) {
    const string &inst_name = entry.first;
    auto inst_it = instance_map.find(inst_name);
    if (inst_it == instance_map.end())
      continue;

    Instance *inst = inst_it->second.get();
    int64_t old_x = inst->x;
    int64_t old_y = inst->y;
    int64_t new_x = entry.second.first;
    int64_t new_y = entry.second.second;

    int connection_count = 0;
    for (const auto &conn_ptr : net->connections) {
      if (conn_ptr->type != NetConnection::Type::INSTANCE_PIN)
        continue;
      if (conn_ptr->instance_name != inst_name)
        continue;
      ++connection_count;
    }

    if (connection_count == 0)
      continue;

    delta_x[old_x] -= connection_count;
    delta_y[old_y] -= connection_count;
    delta_x[new_x] += connection_count;
    delta_y[new_y] += connection_count;
    modified = true;
  }

  if (!modified) {
    auto cache_it = net_hpwl_cache.find(net_name);
    return cache_it != net_hpwl_cache.end() ? cache_it->second : 0;
  }

  int64_t min_x = findMinWithDelta(axis.x_counts, delta_x);
  int64_t max_x = findMaxWithDelta(axis.x_counts, delta_x);
  int64_t min_y = findMinWithDelta(axis.y_counts, delta_y);
  int64_t max_y = findMaxWithDelta(axis.y_counts, delta_y);

  return (max_x - min_x) + (max_y - min_y);
}

void DetailPlacer::gatherNetDeltaForCell(
    const string &cell_name, const pair<int64_t, int64_t> &old_pos,
    const pair<int64_t, int64_t> &new_pos,
    unordered_map<string, pair<std::map<int64_t, int>, std::map<int64_t, int>>>
        &net_deltas) const {

  auto nets_it = inst_to_nets.find(cell_name);
  if (nets_it == inst_to_nets.end())
    return;

  for (const string &net_name : nets_it->second) {
    auto net_it = net_map.find(net_name);
    if (net_it == net_map.end())
      continue;

    Net *net = net_it->second.get();
    for (const auto &conn_ptr : net->connections) {
      if (conn_ptr->type != NetConnection::Type::INSTANCE_PIN)
        continue;
      if (conn_ptr->instance_name != cell_name)
        continue;

      auto &delta_pair = net_deltas[net_name];
      delta_pair.first[old_pos.first] -= 1;
      delta_pair.second[old_pos.second] -= 1;
      delta_pair.first[new_pos.first] += 1;
      delta_pair.second[new_pos.second] += 1;
    }
  }
}

void DetailPlacer::updateNetBoundingBoxesAfterMove(
    const unordered_map<string, pair<int64_t, int64_t>> &old_positions,
    const unordered_set<string> &affected_cells) {

  unordered_map<string, pair<std::map<int64_t, int>, std::map<int64_t, int>>>
      net_deltas;

  for (const string &cell_name : affected_cells) {
    auto old_it = old_positions.find(cell_name);
    if (old_it == old_positions.end())
      continue;

    auto inst_it = instance_map.find(cell_name);
    if (inst_it == instance_map.end())
      continue;

    Instance *inst = inst_it->second.get();
    pair<int64_t, int64_t> new_pos{inst->x, inst->y};
    gatherNetDeltaForCell(cell_name, old_it->second, new_pos, net_deltas);
  }

#ifdef _OPENMP
#pragma omp critical(hpwl_update)
#endif
  for (auto &entry : net_deltas) {
    const string &net_name = entry.first;
    auto axis_it = net_bbox_data.find(net_name);
    if (axis_it == net_bbox_data.end())
      continue;

    NetBBoxData &axis = axis_it->second;
    int64_t old_hpwl = (net_hpwl_cache.find(net_name) != net_hpwl_cache.end())
                           ? net_hpwl_cache.at(net_name)
                           : 0;

    auto &delta_x = entry.second.first;
    auto &delta_y = entry.second.second;

    for (auto &kv : delta_x) {
      if (kv.second == 0)
        continue;
      axis.x_counts[kv.first] += kv.second;
      if (axis.x_counts[kv.first] == 0)
        axis.x_counts.erase(kv.first);
    }

    for (auto &kv : delta_y) {
      if (kv.second == 0)
        continue;
      axis.y_counts[kv.first] += kv.second;
      if (axis.y_counts[kv.first] == 0)
        axis.y_counts.erase(kv.first);
    }

    int64_t new_hpwl = 0;
    if (!axis.x_counts.empty() && !axis.y_counts.empty()) {
      int64_t min_x = axis.x_counts.begin()->first;
      int64_t max_x = axis.x_counts.rbegin()->first;
      int64_t min_y = axis.y_counts.begin()->first;
      int64_t max_y = axis.y_counts.rbegin()->first;
      new_hpwl = (max_x - min_x) + (max_y - min_y);
    }

    net_hpwl_cache[net_name] = new_hpwl;
    total_hpwl += new_hpwl - old_hpwl;
  }
}

void DetailPlacer::buildFixedMacroIndex() {

  fixed_macros.clear();
  row_fixed_macros.clear();

  for (auto &[inst_name, inst_ptr] : instance_map) {

    if (!inst_ptr->is_fixed)
      continue;

    auto macro_it = macro_map.find(inst_ptr->macro_name);
    if (macro_it == macro_map.end())
      continue;

    MACRO *macro = macro_it->second.get();

    FixedMacroBBox bbox;
    bbox.inst_name = inst_name;
    bbox.x_min = inst_ptr->x;
    bbox.x_max = inst_ptr->x + macro->width;
    bbox.y_min = inst_ptr->y;
    bbox.y_max = inst_ptr->y + macro->height;

    fixed_macros.push_back(bbox);
  }

  for (size_t idx = 0; idx < fixed_macros.size(); ++idx) {

    const FixedMacroBBox &bbox = fixed_macros[idx];
    const FixedMacroBBox *bbox_ptr = &fixed_macros[idx];

    auto y_start = y_to_row.lower_bound(bbox.y_min);
    auto y_end = y_to_row.upper_bound(bbox.y_max);

    for (auto it = y_start; it != y_end; ++it) {
      const string &row_name = it->second;
      auto row_it = row_map.find(row_name);
      if (row_it == row_map.end())
        continue;

      Row *row_ptr = row_it->second.get();
      int64_t row_x_min = row_ptr->x;
      int64_t row_x_max = row_ptr->x + row_ptr->width;
      int64_t row_y_min = row_ptr->y;
      int64_t row_y_max = row_ptr->y + row_ptr->height;

      bool overlap_x = !(bbox.x_max <= row_x_min || bbox.x_min >= row_x_max);
      bool overlap_y = !(bbox.y_max <= row_y_min || bbox.y_min >= row_y_max);

      if (overlap_x && overlap_y) {
        row_fixed_macros[row_name].push_back(bbox_ptr);
      }
    }
  }
}

vector<int> DetailPlacer::AuctionAlgorithm(vector<vector<int64_t>> &cost,
                                           double epsilon) {

  int n = cost.size();

  // 限制最大迭代次數，避免過長時間
  const int MAX_ITERATIONS = min(100, n * 2);

  vector<int64_t> u(n + 1, 0), v(n + 1, 0);
  vector<int> match(n + 1, -1), way(n + 1);
  const int64_t INF = 4e18;

  for (int i = 1; i <= n; ++i) {
    vector<int64_t> minv(n + 1, INF);
    vector<char> used(n + 1, false);
    int j0 = 0;
    minv[0] = 0;

    int iter_count = 0;

    do {
      if (++iter_count > MAX_ITERATIONS)
        break;

      used[j0] = true;
      int i0 = match[j0];
      int64_t delta = INF;
      int j1 = -1;

      // 如果 i0 == 0 或 i0 == -1，表示虛擬行或未匹配，跳過此迭代
      if (i0 <= 0) {
        break;
      }

      for (int j = 1; j <= n; ++j) {
        if (used[j])
          continue;
        // 檢查索引有效性
        if (i0 < 1 || i0 > n || j < 1 || j > n)
          continue;
        if (cost[i0 - 1][j - 1] == INVALID)
          continue;
        int64_t cur = cost[i0 - 1][j - 1] - u[i0] - v[j];
        if (cur < minv[j]) {
          minv[j] = cur;
          way[j] = j0;
        }
        if (minv[j] < delta) {
          delta = minv[j];
          j1 = j;
        }
      }

      if (j1 == -1)
        break;

      for (int j = 0; j <= n; ++j) {
        if (used[j]) {
          int matched_i = match[j];
          if (matched_i > 0 && matched_i <= n) {
            u[matched_i] += delta;
          }
          v[j] -= delta;
        } else {
          minv[j] -= delta;
        }
      }
      j0 = j1;
    } while (match[j0] != -1);

    do {
      int j1 = way[j0];
      match[j0] = match[j1];
      j0 = j1;
    } while (j0);
  }

  vector<int> assignment(n, -1);
  for (int j = 1; j <= n; ++j) {
    if (match[j] != -1 && match[j] > 0)
      assignment[match[j] - 1] = j - 1;
  }
  return assignment;
}

void DetailPlacer::solveBipartiteMatching(vector<string> &cells) {

  // 限制處理的 cells 數量以避免過大分區
  const size_t MAX_PARTITION_SIZE = 200;
  size_t original_size = cells.size();

  if (original_size == 0)
    return;

  // 只處理前 MAX_PARTITION_SIZE 個 cells
  size_t process_size = min(original_size, MAX_PARTITION_SIZE);
  vector<string> cells_to_process(cells.begin(), cells.begin() + process_size);

  vector<vector<int64_t>> cost_matrix = this->buildCostMatrix(cells_to_process);

  if (cost_matrix.empty())
    return;

  vector<int> assignment = this->AuctionAlgorithm(cost_matrix, 1.0);

  if (assignment.size() != cells_to_process.size()) {
    // 調整 assignment 大小以匹配 cells_to_process
    assignment.resize(cells_to_process.size(), -1);
  }

  this->applyAssignment(cells_to_process, assignment, cost_matrix);
}

void DetailPlacer::applyAssignment(vector<string> &cells,
                                   vector<int> &assignment,
                                   const vector<vector<int64_t>> &cost_matrix) {

  int n = cells.size();

  vector<int64_t> orig_x(n);
  vector<int64_t> orig_y(n);
  vector<string> orig_row(n);
  vector<string> orig_orientation(n);

  for (int i = 0; i < n; i++) {
    Instance *inst = instance_map[cells[i]].get();
    orig_x[i] = inst->x;
    orig_y[i] = inst->y;
    orig_row[i] = inst_to_row[inst->name];
    orig_orientation[i] = inst->orientation;
  }

  vector<bool> processed(n, false);
  vector<bool> allowed(n, false);

  unordered_map<int, priority_queue<pair<int64_t, int>>> target_sources;
  target_sources.reserve(n);

  for (int i = 0; i < n; ++i) {
    int j = assignment[i];
    if (j == -1 || j == i || j < 0 || j >= (int)cost_matrix.size()) {
      continue;
    }
    if (i >= (int)cost_matrix.size() || j >= (int)cost_matrix[i].size() ||
        cost_matrix[i][j] == INVALID) {
      continue;
    }
    target_sources[j].emplace(cost_matrix[i][j], i);
  }

  // find max gain swap if there are multiple cells want to allocate to same
  // target pos
  for (auto &entry : target_sources) {
    auto &pq = entry.second;
    if (pq.empty())
      continue;
    int best_src = pq.top().second;
    allowed[best_src] = true;
  }

  for (int i = 0; i < n; i++) {

    if (processed[i])
      continue;

    int target_pos = assignment[i];

    if (!allowed[i] || target_pos == -1 || target_pos == i || target_pos < 0 ||
        target_pos >= n || i >= (int)cost_matrix.size() ||
        target_pos >= (int)cost_matrix[i].size() ||
        cost_matrix[i][target_pos] == INVALID) {
      processed[i] = true;
      continue;
    }

    vector<int> cycle;
    int current = i;
    bool isCycle = false;

    while (!processed[current]) {
      int cur_target = assignment[current];
      if (cur_target == -1 || cur_target == current || cur_target < 0 ||
          cur_target >= n || current >= (int)cost_matrix.size() ||
          cur_target >= (int)cost_matrix[current].size() ||
          cost_matrix[current][cur_target] == INVALID) {
        cycle.push_back(current);
        processed[current] = true;
        break;
      }

      cycle.push_back(current);
      processed[current] = true;

      int next = cur_target;
      if (next == i) {
        isCycle = true;
        break;
      }
      if (processed[next]) {
        break;
      }
      current = next;
    }

    if (cycle.empty())
      continue;

    if (isCycle && cycle.size() > 1) {
      bool legalCycle = true;
      vector<pair<int64_t, int64_t>> intervals;
      intervals.reserve(cycle.size());
      for (int idx : cycle) {
        int target_idx = assignment[idx];
        Instance *inst = instance_map[cells[idx]].get();
        Row *target_row = row_map[orig_row[target_idx]].get();
        if (!isPlacementLegal(inst, orig_x[target_idx], target_row, cells[idx],
                              cells[target_idx])) {
          legalCycle = false;
          break;
        }
        int64_t new_x = orig_x[target_idx];
        int64_t width = macro_map[inst->macro_name]->width;
        intervals.push_back({new_x, new_x + width});
      }

      if (legalCycle) {
        for (size_t a = 0; a < intervals.size() && legalCycle; ++a) {
          for (size_t b = a + 1; b < intervals.size(); ++b) {
            auto [ax0, ax1] = intervals[a];
            auto [bx0, bx1] = intervals[b];
            if (!(ax1 <= bx0 || bx1 <= ax0)) {
              legalCycle = false;
              break;
            }
          }
        }
      }

      if (!legalCycle) {
        continue;
      }

      // remove all cycle cells from their rows
      for (int idx : cycle) {
        Instance *inst = instance_map[cells[idx]].get();
        string row_name = inst_to_row[inst->name];
        auto &row_insts = inst_in_row[row_name];
        row_insts.erase(remove(row_insts.begin(), row_insts.end(), inst->name),
                        row_insts.end());
        markRowDirty(row_name);
      }

      // apply assignments simultaneously for the cycle
      for (int idx : cycle) {
        int target_idx = assignment[idx];
        Instance *inst = instance_map[cells[idx]].get();

        inst->x = orig_x[target_idx];
        inst->y = orig_y[target_idx];
        inst->orientation = orig_orientation[target_idx];

        string target_row = orig_row[target_idx];
        inst_in_row[target_row].push_back(inst->name);
        inst_to_row[inst->name] = target_row;
        markRowDirty(target_row);
      }
    } else {
      // process nodes individually
      for (int idx : cycle) {
        int target_idx = assignment[idx];
        if (target_idx == -1 || target_idx == idx || target_idx < 0 ||
            target_idx >= n || idx >= (int)cost_matrix.size() ||
            target_idx >= (int)cost_matrix[idx].size() ||
            cost_matrix[idx][target_idx] == INVALID)
          continue;

        Instance *inst = instance_map[cells[idx]].get();

        Row *target_row_ptr = row_map[orig_row[target_idx]].get();
        if (!isPlacementLegal(inst, orig_x[target_idx], target_row_ptr,
                              cells[idx], cells[target_idx])) {
          continue;
        }

        inst->x = orig_x[target_idx];
        inst->y = orig_y[target_idx];

        string current_row = inst_to_row[inst->name];
        string target_row = orig_row[target_idx];
        markRowDirty(target_row);

        Instance *target_inst = instance_map[cells[target_idx]].get();
        bool same_row_move = current_row == target_row;
        if (target_inst != inst) {
          Row *origin_row_ptr = row_map[current_row].get();
          if (!isPlacementLegal(target_inst, orig_x[idx], origin_row_ptr,
                                cells[target_idx], cells[idx])) {
            // revert placement of inst, keep original state
            inst->x = orig_x[idx];
            inst->y = orig_y[idx];
            continue;
          }
        }

        if (current_row != target_row) {

          auto &current_row_insts = inst_in_row[current_row];
          current_row_insts.erase(remove(current_row_insts.begin(),
                                         current_row_insts.end(), inst->name),
                                  current_row_insts.end());

          inst_in_row[target_row].push_back(inst->name);
          inst_to_row[inst->name] = target_row;
          markRowDirty(current_row);
          markRowDirty(target_row);
        }

        inst->orientation = orig_orientation[target_idx];

        if (target_inst != inst) {
          string target_inst_row = inst_to_row[target_inst->name];
          auto &target_row_insts = inst_in_row[target_inst_row];
          target_row_insts.erase(remove(target_row_insts.begin(),
                                        target_row_insts.end(),
                                        target_inst->name),
                                 target_row_insts.end());

          target_inst->x = orig_x[idx];
          target_inst->y = orig_y[idx];
          inst_in_row[current_row].push_back(target_inst->name);
          inst_to_row[target_inst->name] = current_row;
          target_inst->orientation = orig_orientation[idx];
          markRowDirty(target_inst_row);
          if (!same_row_move)
            markRowDirty(current_row);
          processed[target_idx] = true;
        }
      }
    }
  }
}

void DetailPlacer::concurrentIndependentSetMatching() {

  auto start_time = chrono::steady_clock::now();

  vector<string> maximal_independent_set = this->findMaximalIndependentSet(0);

  if (maximal_independent_set.empty()) {
    auto end_time = chrono::steady_clock::now();
    auto elapsed_ms =
        chrono::duration_cast<chrono::milliseconds>(end_time - start_time)
            .count();
    cout << "[Timing] Independent set matching took " << elapsed_ms << " ms"
         << endl;
    return;
  }

  // 增加 cluster_size 以減少分區數量，降低開銷
  int cluster_size = 256;
  int K = max(1, (int)maximal_independent_set.size() / cluster_size);
  if (maximal_independent_set.size() % cluster_size != 0) {
    K += 1;
  }
  K = min(K, (int)maximal_independent_set.size());

  // 限制最大分區數，避免過多小分區
  const int MAX_PARTITIONS = 32;
  if (K > MAX_PARTITIONS) {
    K = MAX_PARTITIONS;
    cluster_size = (maximal_independent_set.size() + K - 1) / K;
  }

  vector<vector<string>> partitions =
      this->KMeansPartition(maximal_independent_set, K, cluster_size);

  // Sequentially process each partition
  // for (size_t idx = 0; idx < partitions.size(); ++idx) {
  //   auto &p = partitions[idx];
  //   if (p.size() < 3)
  //     continue;
  //   this->solveBipartiteMatching(p);
  // }

  // 並行處理多個分區
#pragma omp parallel for schedule(dynamic, 1)
  for (size_t idx = 0; idx < partitions.size(); ++idx) {
    auto &p = partitions[idx];
    if (p.size() < 3)
      continue;
    this->solveBipartiteMatching(p);
  }

  total_hpwl = initializeNetBoundingBoxes();
  buildAllRowOccupants();

  auto end_time = chrono::steady_clock::now();
  auto elapsed_ms =
      chrono::duration_cast<chrono::milliseconds>(end_time - start_time)
          .count();
  cout << "[Timing] Independent set matching took " << elapsed_ms << " ms"
       << endl;
}

array<pair<int64_t, int64_t>, 2>
DetailPlacer::calcSearchRegion(const string &cell_name) {

  // find all cells connected to cell and choose median_x, median_y as optimal
  // region of cell

  vector<int64_t> coord_x;
  vector<int64_t> coord_y;
  coord_x.reserve(16); // Optimization: Pre-allocate memory
  coord_y.reserve(16); // Optimization: Pre-allocate memory

  int64_t coord_x_min = LLONG_MAX;
  int64_t coord_x_max = LLONG_MIN;
  int64_t coord_y_min = LLONG_MAX;
  int64_t coord_y_max = LLONG_MIN;

  for (auto &net_name : this->inst_to_nets[cell_name]) {

    auto &net = this->net_map[net_name];

    // Optimization: Skip high fanout nets
    if (net->connections.size() > 100) {
      continue;
    }

    int64_t min_x = INT_MAX, min_y = INT_MAX;
    int64_t max_x = INT_MIN, max_y = INT_MIN;
    bool has_valid_conn = false;
    int count = 0;

    for (auto &conn : net->connections) {

      if (conn->instance_name == cell_name) {
        continue;
      }

      int64_t x, y;
      ++count;

      if (conn->type == NetConnection::Type::IO_PIN) {
        // IO pin
        IOPin *pin_it = pin_map[conn->io_pin_name].get();
        x = pin_it->center_x;
        y = pin_it->center_y;
      } else if (conn->type == NetConnection::Type::INSTANCE_PIN) {
        // Instance
        Instance *inst = instance_map[conn->instance_name].get();
        if (!inst)
          continue;
        x = inst->x;
        y = inst->y;
      } else {
        continue;
      }

      // update bounding box
      min_x = min(min_x, x);
      min_y = min(min_y, y);
      max_x = max(max_x, x);
      max_y = max(max_y, y);
      has_valid_conn = true;
    }

    if (has_valid_conn) {

      if (count > 1) {
        coord_x.push_back(min_x); // x_lower
        coord_x.push_back(max_x); // x_upper
        coord_y.push_back(min_y); // y_lower
        coord_y.push_back(max_y); // y_upper
      }
      // have only one connection
      else {
        coord_x.push_back(min_x);
        coord_y.push_back(min_y);
      }

      coord_x_min = min(coord_x_min, min_x);
      coord_x_max = max(coord_x_max, max_x);
      coord_y_min = min(coord_y_min, min_y);
      coord_y_max = max(coord_y_max, max_y);
    }
  }

  // find median number
  pair<int64_t, int64_t> opt_x, opt_y;
  auto selectNth = [](vector<int64_t> values, size_t index) -> int64_t {
    auto nth_it = values.begin() + static_cast<ptrdiff_t>(index);
    std::nth_element(values.begin(), nth_it, values.end());
    return *nth_it;
  };

  coord_x.reserve(16);
  coord_y.reserve(16);

  if (!coord_x.empty()) {
    size_t mid = coord_x.size() / 2;
    if (coord_x.size() % 2 == 1) {
      int64_t median = selectNth(coord_x, mid);
      opt_x.first = opt_x.second = median;
    } else {
      int64_t upper = selectNth(coord_x, mid);
      int64_t lower = selectNth(coord_x, mid - 1);
      opt_x.first = upper;
      opt_x.second = lower;
    }
  }

  if (!coord_y.empty()) {
    size_t mid = coord_y.size() / 2;
    if (coord_y.size() % 2 == 1) {
      int64_t median = selectNth(coord_y, mid);
      opt_y.first = opt_y.second = median;
    } else {
      int64_t upper = selectNth(coord_y, mid);
      int64_t lower = selectNth(coord_y, mid - 1);
      opt_y.first = upper;
      opt_y.second = lower;
    }
  }

  string home_row_name;
  Row *home_row = nullptr;
  auto home_row_it = inst_to_row.find(cell_name);
  if (home_row_it != inst_to_row.end()) {
    home_row_name = home_row_it->second;
    auto row_ptr_it = row_map.find(home_row_name);
    if (row_ptr_it != row_map.end())
      home_row = row_ptr_it->second.get();
  }

  int64_t site_width = 0;
  int64_t site_to_site_dist = 0;
  int64_t times_extend = 4;

  if (home_row) {
    site_to_site_dist = home_row->site_step;
    auto site_width_it = row_site_width.find(home_row_name);
    if (site_width_it != row_site_width.end())
      site_width = site_width_it->second;
  }

  // Fallback: try to get from any row
  if (site_to_site_dist == 0) {
    for (const auto &[row_name, row_ptr] : row_map) {
      if (row_ptr && row_ptr->site_step > 0) {
        site_to_site_dist = row_ptr->site_step;
        break;
      }
    }
  }
  if (site_width == 0 && !row_site_width.empty()) {
    site_width = row_site_width.begin()->second;
  }

  if (site_to_site_dist == 0) {
    site_to_site_dist =
        max<int64_t>(1, (die_area_x_max - die_area_x_min) / 1000);
  }
  if (site_width == 0) {
    site_width = site_to_site_dist;
  }

  int64_t total_expansion =
      times_extend * site_width + (times_extend - 1) * site_to_site_dist;

  if (total_expansion < site_width)
    total_expansion = site_width;
  int64_t expansion_per_side = total_expansion / 2;

  int64_t row_step =
      (home_row && home_row->height > 0) ? home_row->height : site_to_site_dist;
  int64_t expanded_row_step = row_step * times_extend;

  // X 方向退化
  if (opt_x.first == opt_x.second) {
    int64_t center = opt_x.first;
    opt_x.first = max(die_area_x_min, center - expansion_per_side);
    opt_x.second = min(die_area_x_max, center + expansion_per_side);
  }

  // Y 方向退化
  if (opt_y.first == opt_y.second) {
    int64_t center = opt_y.first;
    opt_y.first = max(die_area_y_min, center - expanded_row_step);
    opt_y.second = min(die_area_y_max, center + expanded_row_step);
  }

  // return bbox (x_min, y_min, x_max, y_max)
  return {pair<int64_t, int64_t>{min(opt_x.first, opt_x.second),
                                 min(opt_y.first, opt_y.second)},
          pair<int64_t, int64_t>{max(opt_x.first, opt_x.second),
                                 max(opt_y.first, opt_y.second)}};
}

bool DetailPlacer::legalizeByShifting(const string &row_name,
                                      const string &skip_cell,
                                      const string &candidate_name,
                                      int64_t &candidate_x,
                                      int64_t candidate_width) {

  (void)candidate_name;

  auto row_it = row_map.find(row_name);
  if (row_it == row_map.end())
    return false;

  Row *row = row_it->second.get();
  int64_t row_left = row->x;
  int64_t row_right = row->x + row->width;

  if (candidate_width > row_right - row_left)
    return false;

  vector<string> occupants;
  occupants.reserve(inst_in_row[row_name].size());
  for (const string &name : inst_in_row[row_name]) {
    if (name == skip_cell)
      continue;
    occupants.push_back(name);
  }

  sort(occupants.begin(), occupants.end(),
       [this](const string &a, const string &b) {
         return instance_map.at(a)->x < instance_map.at(b)->x;
       });

  struct Gap {
    int64_t start;
    int64_t end;
  };

  vector<Gap> gaps;
  gaps.reserve(occupants.size() + 1);

  int64_t cursor = row_left;
  for (const string &name : occupants) {
    Instance *inst = instance_map[name].get();
    auto macro_it = macro_map.find(inst->macro_name);
    if (macro_it == macro_map.end())
      continue;
    int64_t inst_start = inst->x;
    int64_t inst_end = inst->x + macro_it->second->width;
    if (inst_start > cursor)
      gaps.push_back(Gap{cursor, inst_start});
    cursor = std::max(cursor, inst_end);
  }

  if (cursor < row_right)
    gaps.push_back(Gap{cursor, row_right});

  if (gaps.empty())
    return false;

  int64_t desired = candidate_x;
  bool found = false;
  int64_t best_x = candidate_x;
  int64_t best_distance = std::numeric_limits<int64_t>::max();

  for (const Gap &gap : gaps) {
    int64_t gap_width = gap.end - gap.start;
    if (gap_width < candidate_width)
      continue;
    int64_t min_pos = gap.start;
    int64_t max_pos = gap.end - candidate_width;
    if (min_pos > max_pos)
      continue;
    int64_t clamped = desired;
    if (clamped < min_pos)
      clamped = min_pos;
    else if (clamped > max_pos)
      clamped = max_pos;
    int64_t distance = std::llabs(clamped - desired);
    if (distance < best_distance) {
      best_distance = distance;
      best_x = clamped;
      found = true;
      if (distance == 0)
        break;
    }
  }

  if (!found)
    return false;

  // Align to site before returning
  candidate_x = snapToSite(row, best_x, candidate_width, false);

  // Verify the aligned position is still valid
  if (candidate_x + candidate_width > row_right)
    candidate_x =
        snapToSite(row, row_right - candidate_width, candidate_width, false);
  if (candidate_x < row_left)
    candidate_x = row_left;

  return true;
}

SwapCandidate DetailPlacer::findBestCellSwapInRow(
    const string &row_name, const string &cell_name,
    const array<pair<int64_t, int64_t>, 2> &search_region, Instance *cell_inst,
    Row *row_has_cell) {

  SwapCandidate best_candidate;
  best_candidate.type = SwapCandidate::NONE;
  best_candidate.gain = LLONG_MIN;

  int64_t x_min = search_region[0].first;
  int64_t x_max = search_region[1].first;

  ensureRowOccupantsReady(row_name);
  std::shared_lock<std::shared_timed_mutex> occ_lock(row_data_mutex);
  auto row_occ_it = row_sorted_occupants.find(row_name);
  if (row_occ_it == row_sorted_occupants.end())
    return best_candidate;

  const auto &occupants = row_occ_it->second;
  RowOccupant probe{x_min, ""};
  constexpr int MAX_CELL_CANDIDATES_PER_ROW = 64;
  int evaluated_candidates = 0;

  // Check cells within x_min to x_max range and find best candidate
  for (auto it = occupants.lower_bound(probe); it != occupants.end(); ++it) {
    // Stop if we pass x_max
    if (it->center_x > x_max)
      break;

    // Limit candidates to prevent timeout
    if (++evaluated_candidates > MAX_CELL_CANDIDATES_PER_ROW)
      break;

    const string &inst_name = it->inst_name;
    Instance *candi_inst = instance_map[inst_name].get();
    if (!candi_inst)
      continue;

    // Avoid swapping with cell itself or fixed cells
    if (candi_inst->is_fixed || candi_inst == cell_inst)
      continue;

    // Check if cell center is within search region [x_min, x_max]
    MACRO *cand_macro = macro_map[candi_inst->macro_name].get();
    int64_t cand_center_x = candi_inst->x + cand_macro->width / 2;

    // Only consider cells within x range
    if (cand_center_x < x_min || cand_center_x > x_max)
      continue;

    // The orientation must be same
    Row *target_row = row_map[row_name].get();
    if (!target_row)
      continue;

    if (!canFlipOrientation(cell_inst->macro_name, cell_inst->orientation,
                            target_row->orientation) ||
        !canFlipOrientation(candi_inst->macro_name, candi_inst->orientation,
                            row_has_cell->orientation))
      continue;

    // Try direct swap first
    auto cell_macro_it = macro_map.find(cell_inst->macro_name);
    auto candi_macro_it = macro_map.find(candi_inst->macro_name);

    int64_t cell_target_x = candi_inst->x;
    int64_t candi_target_x = cell_inst->x;

    if (cell_macro_it != macro_map.end() && target_row) {
      int64_t cell_width = cell_macro_it->second->width;
      cell_target_x = snapToSite(target_row, cell_target_x, cell_width, false);
    }
    if (candi_macro_it != macro_map.end() && row_has_cell) {
      int64_t candi_width = candi_macro_it->second->width;
      candi_target_x =
          snapToSite(row_has_cell, candi_target_x, candi_width, false);
    }

    if (isPlacementLegal(cell_inst, cell_target_x, target_row, cell_name,
                         inst_name) &&
        isPlacementLegal(candi_inst, candi_target_x, row_has_cell, cell_name,
                         inst_name)) {

      if (row_name != row_has_cell->name) {
        int64_t cell_width = cell_macro_it->second->width;
        int64_t candi_width = candi_macro_it->second->width;

        int64_t target_row_usage = getRowCurrentWidth(row_name);
        int64_t source_row_usage = getRowCurrentWidth(row_has_cell->name);

        int64_t target_row_new_usage =
            target_row_usage + cell_width - candi_width;
        int64_t source_row_new_usage =
            source_row_usage + candi_width - cell_width;

        if (target_row_new_usage > target_row->width ||
            target_row_new_usage < 0 ||
            source_row_new_usage > row_has_cell->width ||
            source_row_new_usage < 0) {
          continue;
        }
      }

      // Calculate gain for this swap
      int64_t swap_wl = calculateSwapHPWL(cell_name, inst_name);
      unordered_map<string, pair<int64_t, int64_t>> overrides;
      overrides.reserve(2);
      overrides.emplace(cell_name,
                        pair<int64_t, int64_t>{cell_target_x, target_row->y});
      overrides.emplace(
          inst_name, pair<int64_t, int64_t>{candi_target_x, row_has_cell->y});
      int64_t new_swap_wl =
          calculateSwapHPWLWithOverrides(cell_name, inst_name, overrides);
      int64_t gain = swap_wl - new_swap_wl;

      if (gain > best_candidate.gain) {
        best_candidate.type = SwapCandidate::CELL;
        best_candidate.cell_name = inst_name;
        best_candidate.row_name = row_name;
        best_candidate.gain = gain;
        best_candidate.overrides = overrides;
        best_candidate.override_rows.clear();
        best_candidate.override_rows[cell_name] = row_name;
        best_candidate.override_rows[inst_name] = row_has_cell->name;
      }
      continue; // Try next candidate instead of returning
    }

    // Try swap with shifting-based legalization
    int64_t candidate_width = macro_map[cell_inst->macro_name]->width;
    int64_t adjusted_target_x = candi_inst->x;
    if (!legalizeByShifting(row_name, inst_name, cell_name, adjusted_target_x,
                            candidate_width))
      continue;

    int64_t swap_width = macro_map[candi_inst->macro_name]->width;
    int64_t adjusted_source_x = cell_inst->x;
    if (!legalizeByShifting(row_has_cell->name, cell_name, inst_name,
                            adjusted_source_x, swap_width))
      continue;

    // Align adjusted positions to site
    if (target_row) {
      adjusted_target_x =
          snapToSite(target_row, adjusted_target_x, candidate_width, false);
    }
    if (row_has_cell) {
      adjusted_source_x =
          snapToSite(row_has_cell, adjusted_source_x, swap_width, false);
    }

    // Verify legality after shifting and snapping
    if (!isPlacementLegal(cell_inst, adjusted_target_x, target_row, cell_name,
                          inst_name) ||
        !isPlacementLegal(candi_inst, adjusted_source_x, row_has_cell,
                          cell_name, inst_name))
      continue;

    if (row_name != row_has_cell->name) {
      int64_t cell_width = cell_macro_it->second->width;
      int64_t candi_width = candi_macro_it->second->width;

      int64_t target_row_usage = getRowCurrentWidth(row_name);
      int64_t source_row_usage = getRowCurrentWidth(row_has_cell->name);

      int64_t target_row_new_usage =
          target_row_usage + cell_width - candi_width;
      int64_t source_row_new_usage =
          source_row_usage + candi_width - cell_width;

      if (target_row_new_usage > target_row->width ||
          target_row_new_usage < 0 ||
          source_row_new_usage > row_has_cell->width ||
          source_row_new_usage < 0) {
        continue;
      }
    }

    // Calculate gain for this swap with shifting
    unordered_map<string, pair<int64_t, int64_t>> overrides;
    overrides.reserve(2);
    overrides.emplace(cell_name,
                      pair<int64_t, int64_t>{adjusted_target_x, target_row->y});
    overrides.emplace(
        inst_name, pair<int64_t, int64_t>{adjusted_source_x, row_has_cell->y});

    int64_t swap_wl = calculateSwapHPWL(cell_name, inst_name);
    int64_t new_swap_wl =
        calculateSwapHPWLWithOverrides(cell_name, inst_name, overrides);
    int64_t gain = swap_wl - new_swap_wl;

    if (gain > best_candidate.gain) {
      best_candidate.type = SwapCandidate::CELL;
      best_candidate.cell_name = inst_name;
      best_candidate.row_name = row_name;
      best_candidate.gain = gain;
      best_candidate.overrides = overrides;
      best_candidate.override_rows.clear();
      best_candidate.override_rows[cell_name] = row_name;
      best_candidate.override_rows[inst_name] = row_has_cell->name;
    }
  }

  return best_candidate;
}

SwapCandidate DetailPlacer::findBestSpaceInRow(
    const string &row_name, const string &cell_name,
    const array<pair<int64_t, int64_t>, 2> &search_region, Instance *cell_inst,
    int64_t cell_width, int64_t orig_wl) {

  SwapCandidate best_candidate;
  best_candidate.type = SwapCandidate::NONE;
  best_candidate.gain = LLONG_MIN;

  Row *row = row_map[row_name].get();
  if (!row)
    return best_candidate;

  int64_t x_min = search_region[0].first;
  int64_t x_max = search_region[1].first;

  if (!canFlipOrientation(cell_inst->macro_name, cell_inst->orientation,
                          row->orientation))
    return best_candidate;

  ensureRowOccupantsReady(row_name);
  std::shared_lock<std::shared_timed_mutex> occ_lock(row_data_mutex);
  auto row_occ_it = row_sorted_occupants.find(row_name);
  if (row_occ_it == row_sorted_occupants.end())
    return best_candidate;

  int64_t current_x = row->x;
  const int64_t row_end = row->x + row->width;
  constexpr int MAX_SPACE_CANDIDATES_PER_ROW = 64;
  int spaces_checked = 0;
  bool space_limit_hit = false;

  auto evaluate_gap = [&](int64_t gap_start, int64_t gap_end) {
    if (space_limit_hit || gap_end <= gap_start)
      return;
    if (gap_start + cell_width > row_end)
      return;
    int64_t gap_width = gap_end - gap_start;
    if (gap_width < cell_width)
      return;

    // Only check spaces within search region [x_min, x_max]
    int64_t space_center_x = gap_start + gap_width / 2;

    // Only consider spaces within x range
    if (space_center_x < x_min || space_center_x > x_max)
      return;

    // Limit number of spaces evaluated
    if (++spaces_checked > MAX_SPACE_CANDIDATES_PER_ROW) {
      space_limit_hit = true;
      return;
    }

    int64_t aligned_x = snapToSite(row, gap_start, cell_width, false);
    if (aligned_x + cell_width > gap_end)
      return;

    if (!isPlacementLegal(cell_inst, aligned_x, row, cell_name, ""))
      return;

    // Check row density constraint: ensure move doesn't cause overflow
    // Get current row of cell_name (source row)
    string source_row_name = inst_to_row.at(cell_name);
    int64_t target_row_usage = getRowCurrentWidth(row_name);
    int64_t source_row_usage = getRowCurrentWidth(source_row_name);

    // After move: target_row gains cell_width, source_row loses cell_width
    int64_t target_row_new_usage = target_row_usage + cell_width;
    int64_t source_row_new_usage = source_row_usage - cell_width;

    if (target_row_new_usage > row->width || source_row_new_usage < 0) {
      return; // Skip this gap as it would overflow
    }

    // Calculate gain for this space
    unordered_map<string, pair<int64_t, int64_t>> overrides;
    overrides.reserve(1);
    overrides.emplace(cell_name, pair<int64_t, int64_t>{aligned_x, row->y});
    int64_t new_wl = calculateCellWLWithOverrides(cell_name, overrides);
    int64_t gain = orig_wl - new_wl;

    if (gain > best_candidate.gain) {
      best_candidate.type = SwapCandidate::SPACE;
      best_candidate.space_pos = {aligned_x, row->y};
      best_candidate.row_name = row_name;
      best_candidate.gain = gain;
    }
  };

  // Check gaps up to x_max and find best candidate
  for (const RowOccupant &occupant : row_occ_it->second) {
    if (space_limit_hit)
      break;
    if (occupant.inst_name == cell_name)
      continue;

    Instance *inst = instance_map[occupant.inst_name].get();
    if (!inst)
      continue;
    auto macro_it = macro_map.find(inst->macro_name);
    if (macro_it == macro_map.end())
      continue;

    int64_t start_x = inst->x;
    int64_t end_x = inst->x + macro_it->second->width;

    // Stop if we pass x_max
    if (start_x > x_max)
      break;

    if (start_x > current_x)
      evaluate_gap(current_x, start_x);

    current_x = max(current_x, end_x);

    // Stop early if we've passed the search region
    if (current_x > x_max || current_x + cell_width > row_end)
      break;
  }

  // Check the gap after the last occupant if it's still within search region
  if (!space_limit_hit && current_x <= x_max && current_x < row_end)
    evaluate_gap(current_x, min(row_end, x_max + cell_width));

  return best_candidate;
}

SwapCandidate DetailPlacer::getBestCandidateForCell(
    const string &cell_name,
    const array<pair<int64_t, int64_t>, 2> &search_region) {

  SwapCandidate best_candidate;
  best_candidate.type = SwapCandidate::NONE;
  best_candidate.gain = LLONG_MIN;

  Instance *cell_inst = instance_map[cell_name].get();
  MACRO *cell_macro = macro_map[cell_inst->macro_name].get();
  int64_t cell_width = cell_macro->width;
  Row *row_has_cell = row_map[inst_to_row[cell_name]].get();

  int64_t y_min = search_region[0].second;
  int64_t y_max = search_region[1].second;

  int64_t orig_wl = calculateCellWL(cell_name);

  auto y_start = y_to_row.lower_bound(y_min);
  auto y_end = y_to_row.upper_bound(y_max);

  for (auto it = y_start; it != y_end; ++it) {
    const string &row_name = it->second;

    auto row_it = row_map.find(row_name);
    if (row_it == row_map.end() || !row_it->second)
      continue;

    Row *row_ptr = row_it->second.get();
    if (!row_ptr)
      continue;

    if (row_ptr->y > y_max || row_ptr->y + row_ptr->height < y_min)
      continue; // Skip rows outside search region

    // Row overlaps with search region, evaluate it
    SwapCandidate cell_candidate = findBestCellSwapInRow(
        row_name, cell_name, search_region, cell_inst, row_has_cell);
    SwapCandidate space_candidate = findBestSpaceInRow(
        row_name, cell_name, search_region, cell_inst, cell_width, orig_wl);

    if (cell_candidate.gain > best_candidate.gain) {
      best_candidate = cell_candidate;
    }
    if (space_candidate.gain > best_candidate.gain) {
      best_candidate = space_candidate;
    }
  }

  return best_candidate;
}

void DetailPlacer::applyCandidate(
    const vector<pair<int64_t, string>> &cell_with_heat,
    const vector<SwapCandidate> &candidates) {

  unordered_set<string> already_moved;
  unordered_map<string, vector<pair<int64_t, int64_t>>> occupied_spaces;
  unordered_set<string> reserved_rows;

  assert(cell_with_heat.size() == candidates.size());

  for (size_t idx = 0; idx < candidates.size(); ++idx) {

    const string &cell_name = cell_with_heat[idx].second;
    const SwapCandidate &candidate = candidates[idx];

    if (candidate.type == SwapCandidate::NONE || candidate.gain <= 0)
      continue;

    auto isOverridePlacementLegal = [&](const SwapCandidate &cand) -> bool {
      if (cand.overrides.empty())
        return true;
      for (const auto &entry : cand.overrides) {
        const string &inst_name = entry.first;
        auto inst_it = instance_map.find(inst_name);
        Instance *inst = inst_it->second.get();
        string target_row_name = inst_to_row[inst_name];
        auto row_override = cand.override_rows.find(inst_name);
        if (row_override != cand.override_rows.end())
          target_row_name = row_override->second;
        auto row_it = row_map.find(target_row_name);
        if (row_it == row_map.end())
          return false;
        Row *target_row = row_it->second.get();
        string skip_b;
        if (inst_name == cell_name) {
          skip_b = cand.cell_name;
        } else if (inst_name == cand.cell_name) {
          skip_b = cell_name;
        }
        if (!isPlacementLegal(inst, entry.second.first, target_row, inst_name,
                              skip_b)) {
          return false;
        }

        // Check against occupied_spaces (from previous SPACE moves or CELL
        // swaps in this batch)
        auto occ_it = occupied_spaces.find(target_row_name);
        if (occ_it != occupied_spaces.end()) {
          int64_t cand_x = entry.second.first;
          auto macro_it = macro_map.find(inst->macro_name);
          int64_t cand_w =
              (macro_it != macro_map.end()) ? macro_it->second->width : 0;
          int64_t cand_end = cand_x + cand_w;

          for (const auto &[occ_start, occ_end] : occ_it->second) {
            // Check for overlap: !(end1 <= start2 || start1 >= end2)
            if (cand_x < occ_end && occ_start < cand_end) {
              return false;
            }
          }
        }
      }

      // 3. Check overrides against EACH OTHER (Internal Overlap)
      if (cand.overrides.size() > 1) {
        // Group overrides by target row
        unordered_map<string, vector<pair<int64_t, int64_t>>> row_intervals;
        for (const auto &entry : cand.overrides) {
          const string &inst_name = entry.first;

          // Get target row
          string target_row_name = inst_to_row[inst_name];
          auto row_override = cand.override_rows.find(inst_name);
          if (row_override != cand.override_rows.end())
            target_row_name = row_override->second;

          // Get geometry
          int64_t x = entry.second.first;
          Instance *inst = instance_map[inst_name].get();
          auto macro_it = macro_map.find(inst->macro_name);
          int64_t w =
              (macro_it != macro_map.end()) ? macro_it->second->width : 0;

          row_intervals[target_row_name].push_back({x, x + w});
        }

        for (auto &[r_name, intervals] : row_intervals) {
          if (intervals.size() < 2)
            continue;
          sort(intervals.begin(), intervals.end());
          for (size_t i = 0; i < intervals.size() - 1; ++i) {
            if (intervals[i].second > intervals[i + 1].first) {
              return false; // Internal overlap detected
            }
          }
        }
      }

      return true;
    };

    auto reserve_rows = [&](const vector<string> &rows,
                            vector<string> &reserved_now) {
      unordered_set<string> unique_rows;
      for (const auto &row : rows) {
        if (!row.empty())
          unique_rows.insert(row);
      }

      for (const auto &row : unique_rows) {
        if (reserved_rows.count(row))
          return false;
      }

      for (const auto &row : unique_rows) {
        reserved_rows.insert(row);
        reserved_now.push_back(row);
      }
      return true;
    };

    // candidate type is a cell (action : swap to its position)
    if (candidate.type == SwapCandidate::CELL) {
      Instance *swap_inst = instance_map[candidate.cell_name].get();

      if (already_moved.find(candidate.cell_name) != already_moved.end() ||
          already_moved.find(cell_name) != already_moved.end())
        continue;

      if (!isOverridePlacementLegal(candidate))
        continue;

      if (hasMovedNeighbor(candidate.cell_name, already_moved) ||
          hasMovedNeighbor(cell_name, already_moved))
        continue;

      Instance *inst = instance_map[cell_name].get();
      vector<string> rows_to_reserve = {inst_to_row[cell_name],
                                        inst_to_row[candidate.cell_name]};
      vector<string> reserved_now;
      if (!reserve_rows(rows_to_reserve, reserved_now)) {
        continue;
      }

      pair<int64_t, int64_t> inst_pos_before{inst->x, inst->y};
      pair<int64_t, int64_t> swap_pos_before{swap_inst->x, swap_inst->y};
      string inst_row_before = inst_to_row[inst->name];
      string swap_row_before = inst_to_row[swap_inst->name];
      string inst_ori_before = inst->orientation;
      string swap_ori_before = swap_inst->orientation;
      unordered_map<string, pair<int64_t, int64_t>> old_positions_map = {
          {cell_name, inst_pos_before}, {candidate.cell_name, swap_pos_before}};

      // Backup old positions for ALL overrides
      for (const auto &entry : candidate.overrides) {
        if (old_positions_map.find(entry.first) == old_positions_map.end()) {
          Instance *inst = instance_map[entry.first].get();
          old_positions_map.emplace(entry.first,
                                    pair<int64_t, int64_t>{inst->x, inst->y});
        }
      }

      unordered_set<string> moved_cells{cell_name, candidate.cell_name};
      for (const auto &entry : candidate.overrides) {
        moved_cells.insert(entry.first);
      }

      unordered_map<string, string> old_row_map = {
          {cell_name, inst_row_before}, {candidate.cell_name, swap_row_before}};

      for (const auto &row_entry : candidate.override_rows) {
        if (old_row_map.find(row_entry.first) == old_row_map.end()) {
          auto row_lookup = inst_to_row.find(row_entry.first);
          if (row_lookup != inst_to_row.end()) {
            old_row_map.emplace(row_entry.first, row_lookup->second);
          }
        }
      }

      unordered_map<string, int64_t> row_delta =
          buildRowDeltaForCandidate(candidate, old_row_map);
      if (wouldOverflowRows(row_delta)) {
        for (const auto &row : reserved_now) {
          reserved_rows.erase(row);
        }
        continue;
      }

      if (!candidate.overrides.empty()) {
        auto revert_state = [&](void) {
          for (const auto &row : reserved_now) {
            reserved_rows.erase(row);
          }
          // revert row membership and coordinates
          for (const auto &row_entry : old_row_map) {
            const string &name = row_entry.first;
            const string &original_row = row_entry.second;
            string current_row = inst_to_row[name];
            if (current_row != original_row) {
              auto &current_vec = inst_in_row[current_row];
              current_vec.erase(
                  remove(current_vec.begin(), current_vec.end(), name),
                  current_vec.end());
              inst_in_row[original_row].push_back(name);
              inst_to_row[name] = original_row;
              markRowDirty(current_row);
              markRowDirty(original_row);
            } else {
              markRowDirty(original_row);
            }
          }
          for (const auto &pos_entry : old_positions_map) {
            Instance *restore_inst = instance_map[pos_entry.first].get();
            restore_inst->x = pos_entry.second.first;
            restore_inst->y = pos_entry.second.second;
            string row_name_now = inst_to_row[pos_entry.first];
            Row *row_ptr = row_map[row_name_now].get();
            restore_inst->orientation = row_ptr->orientation;
          }
          already_moved.erase(cell_name);
          already_moved.erase(candidate.cell_name);
        };

        unordered_set<string> affected_rows;
        for (const auto &row_entry : old_row_map)
          affected_rows.insert(row_entry.second);
        for (const auto &row_entry : candidate.override_rows) {
          const string &name = row_entry.first;
          const string &target_row = row_entry.second;
          string current_row = inst_to_row[name];
          affected_rows.insert(target_row);
          if (current_row != target_row) {
            affected_rows.insert(current_row);
            auto &cur_vec = inst_in_row[current_row];
            cur_vec.erase(remove(cur_vec.begin(), cur_vec.end(), name),
                          cur_vec.end());
            inst_in_row[target_row].push_back(name);
            inst_to_row[name] = target_row;
            markRowDirty(current_row);
          }
          markRowDirty(target_row);
        }

        for (const auto &pos_entry : candidate.overrides) {
          Instance *apply_inst = instance_map[pos_entry.first].get();
          Row *row_ptr = row_map[inst_to_row[pos_entry.first]].get();
          auto macro_it = macro_map.find(apply_inst->macro_name);
          int64_t macro_width =
              (macro_it == macro_map.end()) ? 0 : macro_it->second->width;
          int64_t desired_x = pos_entry.second.first;
          int64_t snapped_floor =
              snapToSite(row_ptr, desired_x, macro_width, false);
          int64_t snapped_ceil =
              snapToSite(row_ptr, desired_x, macro_width, true);
          int64_t aligned_x = snapped_floor;
          if (std::llabs(snapped_ceil - desired_x) <
              std::llabs(aligned_x - desired_x)) {
            aligned_x = snapped_ceil;
          }
          apply_inst->x = aligned_x;
          apply_inst->y = row_ptr ? row_ptr->y : pos_entry.second.second;
          if (row_ptr)
            apply_inst->orientation = row_ptr->orientation;
        }

        bool macros_ok = true;
        for (const auto &pos_entry : candidate.overrides) {
          const string &inst_name_override = pos_entry.first;
          Instance *apply_inst = instance_map[inst_name_override].get();
          Row *row_ptr = row_map[inst_to_row[inst_name_override]].get();
          auto macro_list_it = row_fixed_macros.find(row_ptr->name);
          if (macro_list_it != row_fixed_macros.end()) {
            MACRO *inst_macro = macro_map[apply_inst->macro_name].get();
            int64_t inst_x = apply_inst->x;
            int64_t inst_x_end = inst_x + inst_macro->width;
            int64_t inst_y = apply_inst->y;
            int64_t inst_y_end = inst_y + inst_macro->height;
            for (const FixedMacroBBox *macro_bbox : macro_list_it->second) {
              if (macro_bbox->inst_name == inst_name_override)
                continue;
              bool separated_x = (inst_x_end <= macro_bbox->x_min) ||
                                 (inst_x >= macro_bbox->x_max);
              bool separated_y = (inst_y_end <= macro_bbox->y_min) ||
                                 (inst_y >= macro_bbox->y_max);
              if (!(separated_x || separated_y)) {
                macros_ok = false;
                break;
              }
            }
          }
          if (!macros_ok)
            break;
        }

        if (!macros_ok) {
          revert_state();
          continue;
        }

        vector<string> rows_to_validate(affected_rows.begin(),
                                        affected_rows.end());
        if (!areRowsOverlapFree(rows_to_validate)) {
          revert_state();
          continue;
        }

        already_moved.insert(cell_name);
        already_moved.insert(candidate.cell_name);
        updateNetBoundingBoxesAfterMove(old_positions_map, moved_cells);

        // Update occupied_spaces to prevent subsequent SPACE moves from
        // overlapping
        for (const auto &pos_entry : candidate.overrides) {
          Instance *inst = instance_map[pos_entry.first].get();
          string row = inst_to_row[inst->name];
          auto macro_it = macro_map.find(inst->macro_name);
          if (macro_it != macro_map.end()) {
            occupied_spaces[row].push_back(
                {inst->x, inst->x + macro_it->second->width});
          }
        }

        // Update row usage cache based on row_delta
        for (const auto &delta_entry : row_delta) {
          row_usage_cache[delta_entry.first] += delta_entry.second;
        }
      } else {
        for (const auto &row : reserved_now) {
          reserved_rows.erase(row);
        }
      }
    }
    // candidate type is space
    else if (candidate.type == SwapCandidate::SPACE) {

      if (already_moved.find(cell_name) != already_moved.end())
        continue;

      Instance *inst = instance_map[cell_name].get();
      MACRO *macro = macro_map[inst->macro_name].get();
      int64_t cell_width = macro->width;

      string orig_row = inst_to_row[inst->name];
      pair<int64_t, int64_t> orig_pos{inst->x, inst->y};
      string orig_orientation = inst->orientation;
      unordered_map<string, pair<int64_t, int64_t>> old_positions_map;
      old_positions_map.emplace(cell_name, orig_pos);
      unordered_set<string> moved_cells{cell_name};

      int64_t space_x = candidate.space_pos.first;
      int64_t space_y = candidate.space_pos.second;
      int64_t space_x_end = space_x + cell_width;
      const string &row_name = candidate.row_name;

      vector<string> rows_to_reserve = {inst_to_row[cell_name], row_name};
      vector<string> reserved_now;
      if (!reserve_rows(rows_to_reserve, reserved_now)) {
        continue;
      }

      Row *target_row = row_map[row_name].get();
      if (!target_row) {
        for (const auto &row : reserved_now) {
          reserved_rows.erase(row);
        }
        continue;
      }

      unordered_map<string, int64_t> row_delta;
      row_delta[orig_row] -= cell_width;
      row_delta[row_name] += cell_width;
      if (wouldOverflowRows(row_delta)) {
        for (const auto &row : reserved_now) {
          reserved_rows.erase(row);
        }
        continue;
      }

      auto has_conflict = [&](int64_t candidate_x) {
        int64_t candidate_end = candidate_x + cell_width;
        if (candidate_x < target_row->x ||
            candidate_end > target_row->x + target_row->width)
          return true;
        auto occ_it = occupied_spaces.find(row_name);
        if (occ_it != occupied_spaces.end()) {
          for (const auto &[x_start, x_end] : occ_it->second) {
            if (candidate_x < x_end && x_start < candidate_end)
              return true;
          }
        }
        for (const string &other_cell : inst_in_row[row_name]) {
          if (other_cell == cell_name)
            continue;
          Instance *other_inst = instance_map[other_cell].get();
          int64_t other_x = other_inst->x;
          int64_t other_w = macro_map[other_inst->macro_name]->width;
          int64_t other_end = other_x + other_w;
          if (candidate_x < other_end && other_x < candidate_end)
            return true;
        }
        return false;
      };

      int64_t candidate_options[2] = {
          snapToSite(target_row, space_x, cell_width, false),
          snapToSite(target_row, space_x, cell_width, true)};
      bool found_position = false;
      int64_t chosen_space_x = space_x;
      for (int attempt = 0; attempt < 2; ++attempt) {
        int64_t candidate_x = candidate_options[attempt];
        if (attempt == 1 && candidate_x == candidate_options[0])
          continue;
        if (has_conflict(candidate_x))
          continue;
        chosen_space_x = candidate_x;
        found_position = true;
        break;
      }

      if (!found_position) {
        for (const auto &row : reserved_now) {
          reserved_rows.erase(row);
        }
        continue;
      }

      space_x = chosen_space_x;
      space_x_end = space_x + cell_width;
      space_y = target_row->y;

      if (!isPlacementLegal(inst, space_x, target_row, inst->name, "")) {
        for (const auto &row : reserved_now) {
          reserved_rows.erase(row);
        }
        continue;
      }

      already_moved.insert(cell_name);
      inst->x = space_x;
      inst->y = space_y;

      if (orig_row != candidate.row_name) {

        auto &orig_row_insts = inst_in_row[orig_row];
        orig_row_insts.erase(
            remove(orig_row_insts.begin(), orig_row_insts.end(), inst->name),
            orig_row_insts.end());

        inst_in_row[candidate.row_name].push_back(inst->name);
        inst_to_row[inst->name] = candidate.row_name;
      }

      // update instance's orientation
      Row *new_row = row_map[candidate.row_name].get();
      if (inst->orientation != new_row->orientation) {
        if (canFlipOrientation(inst->macro_name, inst->orientation,
                               new_row->orientation)) {
          inst->orientation = new_row->orientation;
        }
      }

      vector<string> rows_to_validate = {inst_to_row[inst->name], orig_row};
      if (!areRowsOverlapFree(rows_to_validate)) {
        inst->orientation = orig_orientation;
        if (orig_row != candidate.row_name) {
          auto &new_row_insts = inst_in_row[candidate.row_name];
          new_row_insts.erase(
              remove(new_row_insts.begin(), new_row_insts.end(), inst->name),
              new_row_insts.end());
          inst_in_row[orig_row].push_back(inst->name);
          inst_to_row[inst->name] = orig_row;
          markRowDirty(orig_row);
          markRowDirty(candidate.row_name);
        }
        inst->x = orig_pos.first;
        inst->y = orig_pos.second;
        already_moved.erase(cell_name);
        for (const auto &row : reserved_now) {
          reserved_rows.erase(row);
        }
        continue;
      }

      markRowDirty(orig_row);
      if (orig_row != candidate.row_name)
        markRowDirty(candidate.row_name);

      updateNetBoundingBoxesAfterMove(old_positions_map, moved_cells);
      occupied_spaces[row_name].push_back({space_x, space_x_end});

      // Update row usage cache: orig_row loses cell_width, row_name gains
      // cell_width
      row_usage_cache[orig_row] -= cell_width;
      row_usage_cache[row_name] += cell_width;
    }
  }
}

size_t DetailPlacer::buildHotCellList(size_t max_cells) {

  cell_with_heat.clear();
  cell_with_heat.reserve(instance_map.size());

  for (auto &[inst_name, inst_ptr] : instance_map) {
    if (inst_ptr->is_fixed)
      continue;

    int64_t heat = 0;
    for (const auto &net : inst_to_nets[inst_name]) {
      auto hpwl_it = net_hpwl_cache.find(net);
      if (hpwl_it != net_hpwl_cache.end())
        heat += hpwl_it->second;
    }

    cell_with_heat.emplace_back(heat, inst_name);
  }

  if (max_cells > 0 && cell_with_heat.size() > max_cells) {
    std::nth_element(
        cell_with_heat.begin(), cell_with_heat.begin() + max_cells,
        cell_with_heat.end(),
        [](const pair<long long, string> &a, const pair<long long, string> &b) {
          if (a.first == b.first)
            return a.second < b.second;
          return a.first > b.first;
        });
    cell_with_heat.resize(max_cells);
  }

  return cell_with_heat.size();
}

bool DetailPlacer::hasMovedNeighbor(
    const string &cell_name, const unordered_set<string> &already_moved) const {

  auto nets_it = inst_to_nets.find(cell_name);
  if (nets_it == inst_to_nets.end())
    return false;

  for (const string &net_name : nets_it->second) {
    auto net_it = net_map.find(net_name);
    if (net_it == net_map.end())
      continue;
    for (const auto &conn : net_it->second->connections) {
      if (conn->instance_name == cell_name)
        continue;
      if (already_moved.find(conn->instance_name) != already_moved.end())
        return true;
    }
  }

  return false;
}

string DetailPlacer::findClosestRowByY(int64_t y) const {

  if (y_to_row.empty())
    return "";

  auto it = y_to_row.lower_bound(y);
  if (it == y_to_row.end()) {
    return std::prev(it)->second;
  }
  if (it == y_to_row.begin())
    return it->second;

  auto prev_it = std::prev(it);
  if (std::llabs(prev_it->first - y) <= std::llabs(it->first - y))
    return prev_it->second;
  return it->second;
}

int64_t DetailPlacer::estimateCellHPWLinRegion(
    const string &cell_name, const array<pair<int64_t, int64_t>, 2> &region) {

  auto inst_it = instance_map.find(cell_name);
  if (inst_it == instance_map.end())
    return 0;
  Instance *inst = inst_it->second.get();
  if (!inst)
    return 0;

  auto macro_it = macro_map.find(inst->macro_name);
  if (macro_it == macro_map.end())
    return calculateCellWL(cell_name);
  MACRO *macro = macro_it->second.get();
  if (!macro)
    return calculateCellWL(cell_name);

  int64_t center_x = (region[0].first + region[1].first) / 2;
  int64_t center_y = (region[0].second + region[1].second) / 2;

  string target_row_name = findClosestRowByY(center_y);
  if (target_row_name.empty()) {
    auto row_it = inst_to_row.find(cell_name);
    if (row_it != inst_to_row.end())
      target_row_name = row_it->second;
  }

  if (target_row_name.empty())
    return calculateCellWL(cell_name);

  Row *target_row = nullptr;
  auto target_row_it = row_map.find(target_row_name);
  if (target_row_it != row_map.end())
    target_row = target_row_it->second.get();
  if (!target_row)
    return calculateCellWL(cell_name);

  int64_t cell_width = macro->width;
  if (cell_width <= 0 || target_row->width < cell_width)
    return calculateCellWL(cell_name);

  int64_t row_min_x = target_row->x;
  int64_t row_max_x = target_row->x + target_row->width - cell_width;
  int64_t target_x = center_x - cell_width / 2;
  if (row_max_x >= row_min_x)
    target_x = clampToRange(target_x, row_min_x, row_max_x);
  else
    target_x = row_min_x;

  target_x = snapToSite(target_row, target_x, cell_width, false);

  unordered_map<string, pair<int64_t, int64_t>> overrides;
  overrides.emplace(cell_name, pair<int64_t, int64_t>{target_x, target_row->y});

  return calculateCellWLWithOverrides(cell_name, overrides);
}

void DetailPlacer::concurrentGlobalSwap() {

  auto start_time = chrono::steady_clock::now();

  const size_t total_cells = all_cells.size();

  search_regions.resize(total_cells);
  vector<int64_t> cell_hpwl(total_cells, 0);
  vector<int64_t> estimated_hpwl(total_cells, LLONG_MAX);
  vector<int64_t> potential_gain(total_cells, 0);
  vector<char> movable(total_cells, 0);

#pragma omp parallel for schedule(static, 1)
  for (size_t idx = 0; idx < total_cells; ++idx) {
    const string &cell_name = all_cells[idx];
    auto inst_it = instance_map.find(cell_name);
    Instance *inst = inst_it->second.get();
    if (inst->is_fixed) {
      search_regions[idx] = {pair<int64_t, int64_t>{0, 0},
                             pair<int64_t, int64_t>{0, 0}};
      continue;
    }
    movable[idx] = 1;
    search_regions[idx] = this->calcSearchRegion(cell_name);
  }

#pragma omp parallel for schedule(static, 1)
  for (size_t idx = 0; idx < total_cells; ++idx) {
    if (!movable[idx])
      continue;

    const string &cell_name = all_cells[idx];
    int64_t hpwl = 0;
    auto nets_it = inst_to_nets.find(cell_name);
    for (const auto &net : nets_it->second) {
      auto hpwl_it = net_hpwl_cache.find(net);
      if (hpwl_it != net_hpwl_cache.end())
        hpwl += hpwl_it->second;
    }
    cell_hpwl[idx] = hpwl;
    estimated_hpwl[idx] =
        estimateCellHPWLinRegion(cell_name, search_regions[idx]);
  }

  vector<size_t> candidate_indices;
  candidate_indices.reserve(total_cells);
  for (size_t idx = 0; idx < total_cells; ++idx) {
    if (!movable[idx])
      continue;
    int64_t gain = cell_hpwl[idx] - estimated_hpwl[idx];
    if (gain <= 0)
      continue;
    potential_gain[idx] = gain;
    candidate_indices.emplace_back(idx);
  }

  size_t limit = std::min(candidate_indices.size(), MAX_GLOBAL_SWAP_CELLS);

  if (candidate_indices.size() > limit) {
    std::nth_element(candidate_indices.begin(),
                     candidate_indices.begin() + limit, candidate_indices.end(),
                     [&](size_t a, size_t b) {
                       if (potential_gain[a] == potential_gain[b])
                         return all_cells[a] < all_cells[b];
                       return potential_gain[a] > potential_gain[b];
                     });
    candidate_indices.resize(limit);
  }

  cell_with_heat.resize(candidate_indices.size());
  candidates.resize(candidate_indices.size());

#pragma omp parallel for schedule(static, 1)
  for (size_t i = 0; i < candidate_indices.size(); ++i) {
    size_t idx = candidate_indices[i];
    const string &cell_name = all_cells[idx];
    candidates[i] =
        this->getBestCandidateForCell(cell_name, search_regions[idx]);
    cell_with_heat[i] = {potential_gain[idx], cell_name};
  }

  this->applyCandidate(cell_with_heat, candidates);
  buildAllRowOccupants();

  auto end_time = chrono::steady_clock::now();
  auto elapsed_ms =
      chrono::duration_cast<chrono::milliseconds>(end_time - start_time)
          .count();

  cout << "[Timing] Global swap took " << elapsed_ms << " ms" << endl;
}

void DetailPlacer::updateInstRowMapping(const string &src_name,
                                        const string &tar_name) {

  string src_row_name = inst_to_row[src_name];
  string tar_row_name = inst_to_row[tar_name];

  auto &src_row_insts = inst_in_row[src_row_name];
  src_row_insts.erase(
      remove(src_row_insts.begin(), src_row_insts.end(), src_name),
      src_row_insts.end());

  auto &tar_row_insts = inst_in_row[tar_row_name];
  tar_row_insts.erase(
      remove(tar_row_insts.begin(), tar_row_insts.end(), tar_name),
      tar_row_insts.end());

  src_row_insts.push_back(tar_name);
  tar_row_insts.push_back(src_name);
  inst_to_row[src_name] = tar_row_name;
  inst_to_row[tar_name] = src_row_name;

  markRowDirty(src_row_name);
  markRowDirty(tar_row_name);
}

void DetailPlacer::markRowDirty(const string &row_name) {
  std::unique_lock<std::shared_timed_mutex> lock(row_data_mutex);
  row_sorted_dirty[row_name] = true;
}

void DetailPlacer::rebuildRowOccupantsForRow(const string &row_name) {
  std::unique_lock<std::shared_timed_mutex> lock(row_data_mutex);
  auto &row_set = row_sorted_occupants[row_name];
  row_set.clear();

  auto insts_it = inst_in_row.find(row_name);
  if (insts_it != inst_in_row.end()) {
    // 優化：先收集到 vector，然後一次性插入到 set（減少查找次數）
    const auto &instances = insts_it->second;
    vector<RowOccupant> temp_occupants;
    temp_occupants.reserve(instances.size());

    for (const string &inst_name : instances) {
      auto inst_it = instance_map.find(inst_name);
      if (inst_it == instance_map.end())
        continue;
      Instance *inst = inst_it->second.get();
      auto macro_it = macro_map.find(inst->macro_name);
      if (macro_it == macro_map.end())
        continue;
      MACRO *macro = macro_it->second.get();
      int64_t center_x = inst->x + macro->width / 2;
      temp_occupants.emplace_back(RowOccupant{center_x, inst_name});
    }

    // 一次性插入到 set（使用 hint 來優化插入）
    row_set.insert(temp_occupants.begin(), temp_occupants.end());
  }

  row_sorted_dirty[row_name] = false;
}

void DetailPlacer::buildAllRowOccupants() {
  {
    std::unique_lock<std::shared_timed_mutex> lock(row_data_mutex);
    row_sorted_occupants.clear();
    row_sorted_dirty.clear();
  }

  // 將 row 名稱轉成 vector，避免在 parallel loop 裡 iterator 互斥
  if (row_names.empty()) {
    row_names.reserve(row_map.size());
    for (const auto &kv : row_map) {
      row_names.emplace_back(kv.first);
    }
  }

#pragma omp parallel for schedule(static, 1)
  for (size_t idx = 0; idx < row_names.size(); ++idx) {
    const string &row_name = row_names[idx];
    // thread-local set，再一次性放入共享 map 以避免鎖 overhead
    std::set<RowOccupant, RowOccupantLess> local_set;
    for (const string &inst_name : inst_in_row[row_name]) {
      auto inst_it = instance_map.find(inst_name);
      if (inst_it == instance_map.end())
        continue;
      Instance *inst = inst_it->second.get();
      auto macro_it = macro_map.find(inst->macro_name);
      if (macro_it == macro_map.end())
        continue;
      MACRO *macro = macro_it->second.get();
      int64_t center_x = inst->x + macro->width / 2;
      local_set.emplace(RowOccupant{center_x, inst_name});
    }
#pragma omp critical
    {
      std::unique_lock<std::shared_timed_mutex> lock(row_data_mutex);
      row_sorted_occupants.emplace(row_name, std::move(local_set));
      row_sorted_dirty[row_name] = false;
    }
  }
}

void DetailPlacer::ensureRowOccupantsReady(const string &row_name) {
  bool needs_rebuild = false;
  {
    std::shared_lock<std::shared_timed_mutex> lock(row_data_mutex);
    auto dirty_it = row_sorted_dirty.find(row_name);
    needs_rebuild = (dirty_it == row_sorted_dirty.end() || dirty_it->second);
  }
  if (needs_rebuild) {
    rebuildRowOccupantsForRow(row_name);
  }
}

SwapCandidate DetailPlacer::findVerticalSwapCandidate(
    const string &cell_name, const string &target_row_name,
    const array<pair<int64_t, int64_t>, 2> &search_region) {

  SwapCandidate best_candidate;
  best_candidate.type = SwapCandidate::NONE;
  best_candidate.gain = LLONG_MIN;

  if (target_row_name.empty())
    return best_candidate;

  auto row_it = row_map.find(target_row_name);
  if (row_it == row_map.end())
    return best_candidate;

  auto inst_it = instance_map.find(cell_name);
  if (inst_it == instance_map.end())
    return best_candidate;

  Instance *cell_inst = inst_it->second.get();
  if (cell_inst->is_fixed)
    return best_candidate;

  auto current_row_it = row_map.find(inst_to_row[cell_name]);
  if (current_row_it == row_map.end())
    return best_candidate;

  Row *current_row = current_row_it->second.get();

  int64_t orig_wl = calculateCellWL(cell_name);

  MACRO *cell_macro = macro_map[cell_inst->macro_name].get();
  int64_t cell_width = cell_macro->width;

  SwapCandidate cell_candidate = findBestCellSwapInRow(
      target_row_name, cell_name, search_region, cell_inst, current_row);
  if (cell_candidate.gain > best_candidate.gain) {
    best_candidate = cell_candidate;
  }

  SwapCandidate space_candidate =
      findBestSpaceInRow(target_row_name, cell_name, search_region, cell_inst,
                         cell_width, orig_wl);
  if (space_candidate.gain > best_candidate.gain) {
    best_candidate = space_candidate;
  }

  return best_candidate;
}

void DetailPlacer::concurrentVerticalSwap() {

  // Integrity Check: Ensure all instances are present in inst_in_row
  // This fixes potential data inconsistency left by concurrentGlobalSwap
  for (const auto &entry : instance_map) {
    if (entry.second->is_fixed)
      continue;
    auto row_it = inst_to_row.find(entry.first);
    if (row_it == inst_to_row.end())
      continue; // Should not happen for movable cells

    string row_name = row_it->second;
    auto &vec = inst_in_row[row_name];
    bool found = false;
    for (const string &s : vec) {
      if (s == entry.first) {
        found = true;
        break;
      }
    }

    if (!found) {
      vec.push_back(entry.first);
    }
  }

  auto start_time = chrono::steady_clock::now();

  const size_t num_cells = buildHotCellList(MAX_VERTICAL_SWAP_CELLS);
  if (num_cells == 0)
    return;

  search_regions.resize(num_cells);
  candidates.resize(num_cells);

#pragma omp parallel for schedule(static, 1)
  for (size_t idx = 0; idx < num_cells; ++idx) {
    search_regions[idx] = this->calcSearchRegion(cell_with_heat[idx].second);
  }

#pragma omp parallel for schedule(static, 1)
  for (size_t idx = 0; idx < num_cells; ++idx) {

    const string &cell_name = cell_with_heat[idx].second;

    string &row_name = inst_to_row[cell_name];
    Row *row = row_map[row_name].get();

    int64_t center_y = row->y + row->height / 2;
    int64_t target_center_y =
        search_regions[idx][0].second + search_regions[idx][1].second / 2;

    SwapCandidate best_candidate;
    best_candidate.type = SwapCandidate::NONE;
    best_candidate.gain = LLONG_MIN;

    if (target_center_y > center_y && !row->up_row.empty()) {
      SwapCandidate up_candidate = this->findVerticalSwapCandidate(
          cell_name, row->up_row, search_regions[idx]);
      if (up_candidate.gain > best_candidate.gain) {
        best_candidate = up_candidate;
      }
    }

    else if (target_center_y < center_y && !row->down_row.empty()) {
      SwapCandidate down_candidate = this->findVerticalSwapCandidate(
          cell_name, row->down_row, search_regions[idx]);
      if (down_candidate.gain > best_candidate.gain) {
        best_candidate = down_candidate;
      }
    }

    candidates[idx] = best_candidate;
  }

  this->applyCandidate(cell_with_heat, candidates);
  buildAllRowOccupants();

  auto end_time = chrono::steady_clock::now();
  auto elapsed_ms =
      chrono::duration_cast<chrono::milliseconds>(end_time - start_time)
          .count();
  cout << "[Timing] Vertical swap took " << elapsed_ms << " ms" << endl;
}

void DetailPlacer::DetailPlace() {

  int64_t final_hpwl = calculateHPWL();
  int64_t best_hpwl = final_hpwl;

  cout << "=== Initial HPWL: " << formatNumber(final_hpwl) << " ===" << endl;

  bool improved = true;
  size_t num_instances = this->instance_map.size();
  auto scaleGlobal = [&](size_t n) -> size_t {
    if (n < 20000)
      return n;
    if (n < 80000)
      return 17500;
    if (n < 250000)
      return std::min<size_t>(12000, n / 8);
    return static_cast<size_t>(n * 0.05);
  };

  auto scaleVertical = [&](size_t n) -> size_t {
    if (n < 20000)
      return n;
    if (n < 80000)
      return 20000;
    if (n < 250000)
      return std::min<size_t>(25000, n / 3);
    return static_cast<size_t>(n * 0.03);
  };

  if (num_instances < 20000) {
    MAX_GLOBAL_SWAP_CELLS = scaleGlobal(num_instances);
    MAX_VERTICAL_SWAP_CELLS = scaleVertical(num_instances);
  } else if (num_instances < 80000) {
    MAX_GLOBAL_SWAP_CELLS = scaleGlobal(num_instances);
    MAX_VERTICAL_SWAP_CELLS = scaleVertical(num_instances);
  } else if (num_instances < 250000) {
    MAX_GLOBAL_SWAP_CELLS = scaleGlobal(num_instances);
    MAX_VERTICAL_SWAP_CELLS = scaleVertical(num_instances);
  } else if (num_instances < 550000) {
    MAX_GLOBAL_SWAP_CELLS = scaleGlobal(num_instances);
    MAX_VERTICAL_SWAP_CELLS = scaleVertical(num_instances);
  } else {
    MAX_GLOBAL_SWAP_CELLS = scaleGlobal(num_instances);
    MAX_VERTICAL_SWAP_CELLS = scaleVertical(num_instances);
    WINDOW_SIZE = 3;
  }

  constexpr double TOTAL_BUDGET_SEC = 280.0;
  constexpr double WRITE_DEF_RESERVE_SEC = 30.0;

  double preprocess_sec = static_cast<double>(preprocess_time_ms) / 1000.0;
  double time_limit =
      std::max(0.0, TOTAL_BUDGET_SEC - preprocess_sec - WRITE_DEF_RESERVE_SEC);

  auto start_time = chrono::steady_clock::now();
  int i = 0;
  double elapsed;

  // Time estimation variables (in seconds)
  double gs_time = 0.0;
  double vs_time = 0.0;
  double lr_time = 0.0;

  while (improved) {

    auto curr_time = chrono::steady_clock::now();
    elapsed =
        chrono::duration_cast<chrono::seconds>(curr_time - start_time).count();

    if (elapsed > time_limit)
      break;

    improved = false;

    // 1. Global Swap
    if (i > 0 && (elapsed + gs_time * 1.1 > time_limit))
      break;

    auto step_start = chrono::steady_clock::now();
    concurrentGlobalSwap();
    auto step_end = chrono::steady_clock::now();
    gs_time =
        chrono::duration_cast<chrono::duration<double>>(step_end - step_start)
            .count();

    curr_time = chrono::steady_clock::now();
    elapsed =
        chrono::duration_cast<chrono::seconds>(curr_time - start_time).count();
    if (elapsed > time_limit)
      break;

    // 2. Vertical Swap
    if (i > 0 && (elapsed + vs_time * 1.1 > time_limit))
      break;

    step_start = chrono::steady_clock::now();
    concurrentVerticalSwap();
    step_end = chrono::steady_clock::now();
    vs_time =
        chrono::duration_cast<chrono::duration<double>>(step_end - step_start)
            .count();

    curr_time = chrono::steady_clock::now();
    elapsed =
        chrono::duration_cast<chrono::seconds>(curr_time - start_time).count();
    if (elapsed > time_limit)
      break;

    // 3. Local Reordering
    if (i > 0 && (elapsed + lr_time * 1.1 > time_limit))
      break;

    step_start = chrono::steady_clock::now();
    concurrentLocalReordering();
    step_end = chrono::steady_clock::now();
    lr_time =
        chrono::duration_cast<chrono::duration<double>>(step_end - step_start)
            .count();

    curr_time = chrono::steady_clock::now();
    elapsed =
        chrono::duration_cast<chrono::seconds>(curr_time - start_time).count();
    if (elapsed > time_limit)
      break;

    final_hpwl = calculateHPWL();

    ++i;
    cout << "HPWL after iter ->" << i << " : " << formatNumber(final_hpwl)
         << endl;
    cout << "=======================================================" << endl;

    if (final_hpwl < best_hpwl) {
      best_hpwl = final_hpwl;
      improved = true;
    }
  }

  // if (checkOverlap()) {
  //   exit(1);
  // }
  writeDEF(IN_DEF, OUT_DEF);
}

bool DetailPlacer::checkOverlap() {
  bool has_overlap = false;

  unordered_map<string, vector<string>> row_to_cells;
  for (auto &[inst_name, inst_ptr] : instance_map) {
    if (inst_ptr->is_fixed)
      continue;
    auto row_it = inst_to_row.find(inst_name);
    if (row_it == inst_to_row.end())
      continue;
    string row_name = row_it->second;
    row_to_cells[row_name].push_back(inst_name);
  }

  for (auto &[row_name, inst_names] : row_to_cells) {

    vector<pair<string, pair<int64_t, int64_t>>> cells_with_pos;

    for (const string &inst_name : inst_names) {
      auto inst_it = instance_map.find(inst_name);
      if (inst_it == instance_map.end())
        continue;

      Instance *inst = inst_it->second.get();
      if (inst->is_fixed)
        continue;

      auto macro_it = macro_map.find(inst->macro_name);
      if (macro_it == macro_map.end())
        continue;

      MACRO *macro = macro_it->second.get();
      int64_t x_start = inst->x;
      int64_t x_end = inst->x + macro->width;

      cells_with_pos.push_back({inst_name, {x_start, x_end}});
    }

    if (cells_with_pos.empty())
      continue;

    sort(cells_with_pos.begin(), cells_with_pos.end(),
         [](const pair<string, pair<int64_t, int64_t>> &a,
            const pair<string, pair<int64_t, int64_t>> &b) {
           return a.second.first < b.second.first;
         });

    for (size_t i = 0; i < cells_with_pos.size(); i++) {
      for (size_t j = i + 1; j < cells_with_pos.size(); j++) {
        int64_t x1_start = cells_with_pos[i].second.first;
        int64_t x1_end = cells_with_pos[i].second.second;
        int64_t x2_start = cells_with_pos[j].second.first;
        int64_t x2_end = cells_with_pos[j].second.second;

        if (x1_end <= x2_start) {
          break;
        }

        if (x1_end > x2_start && x2_end > x1_start) {
          has_overlap = true;
          cout << "Overlap detected in row " << row_name << ":" << endl;
          cout << "  Cell " << cells_with_pos[i].first << " [" << x1_start
               << ", " << x1_end << "]" << endl;
          cout << "  Cell " << cells_with_pos[j].first << " [" << x2_start
               << ", " << x2_end << "]" << endl;
        }
      }
    }

    // 檢查與 fixed macro 的重疊
    auto macro_it = row_fixed_macros.find(row_name);
    if (macro_it != row_fixed_macros.end()) {
      for (const FixedMacroBBox *macro_bbox : macro_it->second) {
        int64_t macro_x_start = macro_bbox->x_min;
        int64_t macro_x_end = macro_bbox->x_max;

        for (const auto &cell : cells_with_pos) {
          int64_t cell_start = cell.second.first;
          int64_t cell_end = cell.second.second;

          if (cell_end > macro_x_start && macro_x_end > cell_start) {
            has_overlap = true;
            cout << "Overlap detected between cell " << cell.first
                 << " and fixed macro " << macro_bbox->inst_name << " in row "
                 << row_name << endl;
            cout << "  Cell interval: [" << cell_start << ", " << cell_end
                 << "]" << endl;
            cout << "  Macro interval: [" << macro_x_start << ", "
                 << macro_x_end << "]" << endl;
          }
        }
      }
    }
  }

  return has_overlap;
}

int main(int argc, char *argv[]) {

  if (argc != 4) {
    throw std::runtime_error("expect for 4 argument : <execute_file> <input "
                             "LEF> <input DEF> <output DEF>");
  }

  string IN_LEF = argv[1];
  string IN_DEF = argv[2];
  string OUT_DEF = argv[3];

  try {
    DetailPlacer DP(IN_LEF, IN_DEF, OUT_DEF);
    DP.DetailPlace();

  } catch (const exception &e) {
    cout << "there is an exception :" << endl;
    cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
