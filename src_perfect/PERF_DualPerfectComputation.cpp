// Dual chain operations for the classical well-rounded complex.
#include "NumberTheory.h"
#include "perfect_complex.h"
#include "Group.h"
#include "Permutation.h"
#include <charconv>
#include <limits>
#include <sstream>

namespace {
using Rational = mpq_class;
using Integer = mpz_class;
using Permutation = permutalib::SingleSidedPerm<uint32_t>;
using Group = permutalib::Group<Permutation, Integer>;
using Enumeration = FullComplexEnumeration<Rational, Integer, Group>;
using CellIndex = ComplexBuilder<Rational, Integer, Group>;
using Chain = std::vector<PerfectFaceEntry<Rational, Integer>>;
using Incidences = std::vector<BoundEntry<Integer>>;
using BoundaryRow = std::vector<std::pair<size_t, int>>;

Chain read_chain(std::istream &input, size_t number_of_orbits, int lattice_rank) {
  size_t size;
  if (!(input >> size)) {
    throw std::invalid_argument("Expected a chain length");
  }
  Chain chain;
  for (size_t i = 0; i < size; ++i) {
    int orbit, rows, cols;
    Rational value;
    if (!(input >> orbit >> value >> rows >> cols) || orbit < 0 ||
        static_cast<size_t>(orbit) >= number_of_orbits || value.get_den() == 0 ||
        rows != lattice_rank || cols != lattice_rank) {
      throw std::invalid_argument("Invalid chain term");
    }
    value.canonicalize();
    MyMatrix<Integer> matrix(rows, cols);
    for (int row = 0; row < rows; ++row) {
      for (int col = 0; col < cols; ++col) {
        if (!(input >> matrix(row, col))) {
          throw std::invalid_argument("Incomplete chain matrix");
        }
      }
    }
    if (T_abs(DeterminantMat(matrix)) != 1) {
      throw std::invalid_argument("Chain matrices must be unimodular");
    }
    chain.push_back({orbit, std::move(value), std::move(matrix)});
  }
  return chain;
}

Rational augmentation(Chain const &chain) {
  Rational total(0);
  for (auto const &term : chain) {
    total += term.value;
  }
  return total;
}

// The degree-zero incidence matrix is an oriented graph. Solve on a
// spanning forest so large vertex patches need only sparse storage.
std::optional<MyVector<Rational>>
solve_vertex_patch(std::vector<BoundaryRow> const &boundaries,
                   MyVector<Rational> totals) {
  struct Edge {
    size_t other;
    size_t index;
    int sign;
  };
  size_t n_vertices = totals.size();
  std::vector<std::vector<Edge>> adjacency(n_vertices);
  for (size_t i = 0; i < boundaries.size(); ++i) {
    auto const &ends = boundaries[i];
    if (ends.size() != 2 || ends[0].second + ends[1].second != 0) {
      throw std::logic_error("Invalid dual edge boundary");
    }
    auto [u, sign_u] = ends[0];
    auto [v, sign_v] = ends[1];
    adjacency[u].push_back({v, i, sign_v});
    adjacency[v].push_back({u, i, sign_u});
  }

  MyVector<Rational> solution = ZeroVector<Rational>(boundaries.size());
  std::vector<bool> visited(n_vertices);
  std::vector<Edge> parent(n_vertices);
  for (size_t root = 0; root < n_vertices; ++root) {
    if (visited[root] || totals(root) == 0) {
      continue;
    }
    std::vector<size_t> order{root};
    visited[root] = true;
    for (size_t i = 0; i < order.size(); ++i) {
      size_t vertex = order[i];
      for (auto const &edge : adjacency[vertex]) {
        if (!visited[edge.other]) {
          visited[edge.other] = true;
          parent[edge.other] = {vertex, edge.index, edge.sign};
          order.push_back(edge.other);
        }
      }
    }
    for (size_t i = order.size(); i > 1; --i) {
      size_t vertex = order[i - 1];
      auto const &edge = parent[vertex];
      solution(edge.index) = edge.sign * totals(vertex);
      totals(edge.other) += totals(vertex);
    }
    if (totals(root) != 0) {
      return {};
    }
  }
  return solution;
}

std::optional<MyVector<Rational>>
solve_patch(int degree, std::vector<BoundaryRow> const &boundaries,
            MyVector<Rational> const &target) {
  if (degree == 0) {
    return solve_vertex_patch(boundaries, target);
  }
  // Rank-four patches have many more cells than incidences per cell.
  // Eliminate unit pivots on the sparse equations, keeping each pivot
  // equation for back substitution. This never introduces a denominator.
  SmithSparseWork<Integer> system(target.size(), boundaries.size());
  for (int j = 0; j < system.nbCol; ++j) {
    for (auto [i, sign] : boundaries[j]) {
      system.set_entry(i, j, sign);
    }
  }
  auto scaled = RemoveFractionVectorPlusCoeffRing(target);
  auto &rhs = scaled.TheVect;
  auto &rows = system.rows;
  auto &cols = system.cols;
  std::set<std::pair<size_t, int>> pending;
  for (int i = 0; i < system.nbRow; ++i) {
    pending.emplace(rows[i].size(), i);
  }
  std::vector<std::pair<int, int>> pivots;
  while (!pending.empty()) {
    int i = pending.begin()->second;
    pending.erase(pending.begin());
    if (rows[i].empty()) {
      if (rhs(i) != 0) {
        return {};
      }
      continue;
    }
    int pivot = -1;
    for (auto const &[j, value] : rows[i]) {
      if (IsUnitForPivot(value) &&
          (pivot == -1 || cols[j].size() < cols[pivot].size())) {
        pivot = j;
      }
    }
    if (pivot == -1) {
      // A later elimination can still change this equation.
      continue;
    }
    pivots.emplace_back(i, pivot);
    for (auto const &[j, value] : rows[i]) {
      cols[j].erase(i);
    }
    while (!cols[pivot].empty()) {
      int k = *cols[pivot].begin();
      Integer factor = rows[k].at(pivot) * rows[i].at(pivot);
      pending.erase({rows[k].size(), k});
      rhs(k) -= factor * rhs(i);
      for (auto const &[j, value] : rows[i]) {
        auto &entry = rows[k][j];
        entry -= factor * value;
        if (entry == 0) {
          rows[k].erase(j);
          cols[j].erase(k);
        } else {
          cols[j].insert(k);
        }
      }
      pending.emplace(rows[k].size(), k);
    }
  }

  // Solve the remaining non-unit equations with the integral solver.
  MyVector<Integer> solution = ZeroVector<Integer>(system.nbCol);
  std::vector<int> active;
  std::set<int> equations;
  for (int j = 0; j < system.nbCol; ++j) {
    if (!cols[j].empty()) {
      active.push_back(j);
      equations.insert(cols[j].begin(), cols[j].end());
    }
  }
  if (!active.empty()) {
    MyMatrix<Integer> matrix(active.size(), equations.size());
    MyVector<Integer> remaining(equations.size());
    size_t i = 0;
    for (int k : equations) {
      remaining(i) = rhs(k);
      for (size_t j = 0; j < active.size(); ++j) {
        matrix(j, i) = rows[k][active[j]];
      }
      ++i;
    }
    auto core = SolutionIntMat(matrix, remaining);
    if (!core) {
      return {};
    }
    for (size_t j = 0; j < active.size(); ++j) {
      solution(active[j]) = (*core)(j);
    }
  }
  for (auto it = pivots.rbegin(); it != pivots.rend(); ++it) {
    auto [i, pivot] = *it;
    for (auto const &[j, value] : rows[i]) {
      rhs(i) -= value * solution(j);
    }
    solution(pivot) = rows[i].at(pivot) * rhs(i);
  }
  return UniversalVectorConversion<Rational, Integer>(solution) / scaled.TheMult;
}

class DualPerfectComplex {
  Enumeration const &primal;
  std::ostream &log;
  int const top_degree;
  std::vector<int> vertex_signs;
  std::vector<std::vector<std::optional<Incidences>>> orbit_boundaries;

  Incidences const &orbit_boundary(int degree, int orbit) {
    auto &cached = orbit_boundaries[degree][orbit];
    if (!cached) {
      Incidences result;
      if (degree > 0) {
        auto const &face = primal.levels[degree].l_faces[orbit];
        auto upper = get_all_upper_faces(primal, degree, orbit, log);
        MyMatrix<Integer> face_key = tot_set(face.EXT);
        for (auto &parent : upper.second) {
          auto const &facets =
              primal.boundaries[degree - 1].ll_bound[parent.iOrb].l_bound;
          size_t before = result.size();
          for (auto const &facet : facets) {
            if (facet.iOrb != orbit) {
              continue;
            }
            MyMatrix<Integer> translation = facet.M * parent.M;
            MyMatrix<Integer> translated = face.EXT * translation;
            if (tot_set(translated) != face_key) {
              continue;
            }
            // Transpose the incidence in the transported primal bases.
            int sign = get_face_orientation(face.EXT, primal.pctdi.LinSpa.ListMat,
                                            face.or_info, translation);
            result.push_back({parent.iOrb, facet.sign * sign, std::move(parent.M)});
            break;
          }
          if (before == result.size()) {
            throw std::logic_error("Dual incidence has no matching primal facet");
          }
        }
      }
      cached = std::move(result);
    }
    return *cached;
  }

public:
  DualPerfectComplex(Enumeration const &primal, int rank, std::ostream &log)
      : primal(primal), log(log), top_degree(rank * (rank - 1) / 2),
        orbit_boundaries(top_degree + 1) {
    // Pivot columns can occur in a different order for each perfect cone.
    // Compare their chosen row bases in the same ambient coordinates.
    auto const &vertices = primal.levels[0].l_faces;
    auto const &reference = vertices.front().or_info;
    for (auto const &vertex : vertices) {
      auto info = reference;
      info.ListRowSelect = vertex.or_info.ListRowSelect;
      vertex_signs.push_back(get_face_orientation(
          vertex.EXT, primal.pctdi.LinSpa.ListMat, info, IdentityMat<Integer>(rank)));
    }
    for (int degree = 0; degree <= top_degree; ++degree) {
      orbit_boundaries[degree].resize(primal.levels[degree].l_faces.size());
    }
  }

  size_t number_of_orbits(int degree) const {
    if (degree > top_degree) {
      return 0;
    }
    return primal.levels[degree].l_faces.size();
  }

  // ChainBuilder uses primal orientations. The dual also carries the
  // ambient orientation of Sym^2, which transforms by det(M)^(rank+1).
  // Align all perfect cones with the first one so every vertex augments to 1.
  int dual_sign(int degree, int orbit, MyMatrix<Integer> const &matrix) const {
    int sign = 1;
    if (matrix.rows() % 2 == 0 && DeterminantMat(matrix) < 0) {
      sign = -1;
    }
    if (degree == 0) {
      sign *= vertex_signs[orbit];
    }
    return sign;
  }

  void change_basis(int degree, Chain &chain) const {
    for (auto &term : chain) {
      term.value *= dual_sign(degree, term.iOrb, term.M);
    }
  }

  void write_complex(std::ostream &out) {
    out << "rec(cellDimension:=" << top_degree << ",cells:=[";
    for (int degree = 0; degree <= top_degree; ++degree) {
      if (degree != 0) {
        out << ",\n";
      }
      out << "[";
      auto const &faces = primal.levels[degree].l_faces;
      for (size_t i = 0; i < faces.size(); ++i) {
        if (i != 0) {
          out << ",\n";
        }
        out << "rec(EXT:=";
        WriteMatrixGAP(out, faces[i].EXT);
        out << ",stabilizerGenerators:=";
        WriteListMatrixGAP(out, faces[i].l_gens);
        out << ",boundary:=";
        Chain terms;
        for (auto const &entry : orbit_boundary(degree, i)) {
          terms.push_back({entry.iOrb, Rational(entry.sign), entry.M});
        }
        change_basis(degree - 1, terms);
        WriteListPerfectFaceEntryGAP(out, terms);
        out << ")";
      }
      out << "]";
    }
    out << "])";
  }

  Chain boundary(int degree, Chain const &chain) {
    ChainBuilder<Rational, Integer, Group> result(degree - 1, primal, log);
    for (auto const &term : chain) {
      for (auto const &entry : orbit_boundary(degree, term.iOrb)) {
        result.f_insert(entry.sign * term.value, entry.iOrb, entry.M * term.M);
      }
    }
    return result.get_faces();
  }

  std::optional<Chain> lift(int degree, Chain const &chain) {
    if (chain.empty()) {
      return Chain{};
    }
    Chain cycle = chain_simplification(degree, chain, primal, log);
    if (cycle.empty()) {
      return Chain{};
    }
    if (degree == 0) {
      change_basis(0, cycle);
      if (augmentation(cycle) != 0) {
        return {};
      }
    } else if (degree == top_degree || !boundary(degree, cycle).empty()) {
      return {};
    }

    CellIndex targets(degree, primal, log);
    CellIndex candidates(degree + 1, primal, log);
    for (auto const &term : cycle) {
      targets.f_insert(term.iOrb, term.M);
    }
    size_t expanded = 0;
    std::vector<BoundaryRow> boundaries;
    while (expanded < targets.get_faces().size()) {
      // Find cofaces on the new layer and register every face in their
      // boundaries, including those outside the current support.
      size_t layer_end = targets.get_faces().size();
      for (; expanded < layer_end; ++expanded) {
        auto const &cell = targets.get_faces()[expanded];
        for (auto const &entry : primal.boundaries[degree].ll_bound[cell.iOrb].l_bound) {
          candidates.f_insert(entry.iOrb, entry.M * cell.M);
        }
      }
      auto const &faces = candidates.get_faces();
      if (boundaries.size() == faces.size()) {
        break;
      }
      for (size_t i = boundaries.size(); i < faces.size(); ++i) {
        auto const &cell = faces[i];
        BoundaryRow row;
        for (auto const &entry : orbit_boundary(degree + 1, cell.iOrb)) {
          MyMatrix<Integer> matrix = entry.M * cell.M;
          targets.f_insert(entry.iOrb, matrix);
          auto [pos, sign] = targets.get_position(entry.iOrb, matrix);
          // The forest solver expects one positive and one negative end.
          // Its target above was already converted to the vertex basis.
          if (degree == 0) {
            auto const &vertex = targets.get_faces()[pos];
            sign *= dual_sign(0, vertex.iOrb, vertex.M);
          }
          row.emplace_back(pos, entry.sign * sign);
        }
        boundaries.push_back(std::move(row));
      }

      MyVector<Rational> target = ZeroVector<Rational>(targets.get_faces().size());
      for (size_t i = 0; i < cycle.size(); ++i) {
        // The first cells inserted into targets were the normalized cycle.
        target(i) = cycle[i].value;
      }
#ifdef DEBUG_PERFECT_COMPLEX
      log << "PERFCOMP dual lift: " << faces.size() << " candidates and "
          << target.size() << " boundary cells\n";
#endif
      auto solution = solve_patch(degree, boundaries, target);
      if (solution) {
        Chain filling;
        for (size_t i = 0; i < faces.size(); ++i) {
          if ((*solution)(i) != 0) {
            filling.push_back({faces[i].iOrb, (*solution)(i), faces[i].M});
          }
        }
        return filling;
      }
    }
    throw std::logic_error("Exhausted the dual incidence component without a filling");
  }
};

void query(DualPerfectComplex &dual, int lattice_rank, std::string_view command,
           int degree, std::istream &input, std::ostream &out) {
  if (command == "complex") {
    out << "return ";
    dual.write_complex(out);
  } else {
    Chain chain = read_chain(input, dual.number_of_orbits(degree), lattice_rank);
    if (command == "boundary") {
      out << "return ";
      if (degree == 0) {
        out << augmentation(chain);
      } else {
        dual.change_basis(degree, chain);
        Chain result = dual.boundary(degree, chain);
        dual.change_basis(degree - 1, result);
        WriteListPerfectFaceEntryGAP(out, result);
      }
    } else {
      dual.change_basis(degree, chain);
      auto filling = dual.lift(degree, chain);
      out << "return ";
      if (filling) {
        dual.change_basis(degree + 1, *filling);
        WriteListPerfectFaceEntryGAP(out, *filling);
      } else {
        out << "fail";
      }
    }
  }
  out << ";\n";
}

// A request is a header followed by exactly size bytes of chain input.
// Consume it before parsing so an invalid term cannot affect the next query.
void serve(DualPerfectComplex &dual, int rank, std::istream &input,
           std::ostream &out) {
  std::string command;
  int degree;
  size_t size;
  while (input >> command >> degree >> size) {
    if (input.get() != '\n') {
      throw std::invalid_argument("Invalid request header");
    }
    std::string data(size, ' ');
    if (!input.read(data.data(), size)) {
      throw std::invalid_argument("Truncated request");
    }
    std::istringstream chain(data);
    try {
      if (degree < 0 || (command != "complex" && command != "boundary" &&
                         command != "lift")) {
        throw std::invalid_argument("Invalid request");
      }
      query(dual, rank, command, degree, chain, out);
    } catch (std::invalid_argument const &) {
      out << "invalid;\n";
    }
    out.flush();
  }
}

void run(int argc, char **argv, std::istream &input, std::ostream &out,
         std::ostream &log) {
  auto parse_integer = [](std::string_view argument) {
    int value;
    auto parsed = std::from_chars(argument.begin(), argument.end(), value);
    if (parsed.ec != std::errc{} || parsed.ptr != argument.end() || value < 0) {
      throw std::invalid_argument("Expected a nonnegative integer");
    }
    return value;
  };
  int lattice_rank = 3;
  int first = 1;
  if (argc >= 3 && std::string_view(argv[1]) == "--rank") {
    lattice_rank = parse_integer(argv[2]);
    // The full symmetric space uses rank*(rank+1)/2 coordinates.
    if (lattice_rank < 2 ||
        lattice_rank >= std::numeric_limits<int>::max() / lattice_rank) {
      throw std::invalid_argument("Invalid lattice rank");
    }
    first = 3;
  }
  std::string_view command = argc > first ? argv[first] : "";
  int degree = 0;
  if (argc == first + 2 && (command == "boundary" || command == "lift")) {
    degree = parse_integer(argv[first + 1]);
  } else if (argc != first + 1 || (command != "complex" && command != "serve")) {
    throw std::invalid_argument(
        "Usage: PERF_DualPerfectComputation [--rank N] serve | complex | boundary DEGREE | lift DEGREE");
  }

  auto space = ComputeCanonicalSpace<Rational>(lattice_rank);
  space.is_self_dual = true;
  // The dual search only needs the primal incidences, not the data used for
  // the primal cycle filler.
  PerfectComplexOptions options{true, true, false};
  Enumeration primal =
      get_full_complex_enumeration_kernel<Rational, Integer, Group>(space, options, log);
  DualPerfectComplex dual(primal, lattice_rank, log);

  if (command == "serve") {
    serve(dual, lattice_rank, input, out);
  } else {
    query(dual, lattice_rank, command, degree, input, out);
  }
}
} // namespace

int main(int argc, char **argv) {
  maybe_install_gmp_pool();
#ifdef DEBUG_PERFECT_COMPLEX
  std::ostream &log = std::cerr;
#else
  std::ostream log(nullptr);
#endif
  try {
    run(argc, argv, std::cin, std::cout, log);
  } catch (std::invalid_argument const &error) {
#ifdef SANITY_CHECK_PERFECT_COMPLEX
    std::cerr << error.what() << "\n";
#endif
    return 2;
  } catch (TerminalException const &error) {
    return error.eVal;
  } catch (std::exception const &error) {
#ifdef SANITY_CHECK_PERFECT_COMPLEX
    std::cerr << error.what() << "\n";
#endif
    return 1;
  }
}
