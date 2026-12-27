// Independent Monte Carlo reference for the validation scenes. Geometry is
// periodic in x and y. An intercepted photon is redistributed uniformly over
// the entire receiving organ, with equal diffuse reflection and transmission.
// The optional opaque mode makes pavement a one-sided upward reflector.
// Compile with a C++17 compiler and threads, e.g. c++ -O3 -std=c++17 -pthread.
#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <functional>
#include <future>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

namespace {
using std::size_t;
constexpr double infinity = std::numeric_limits<double>::infinity();
constexpr double pi = 3.14159265358979323846;
constexpr double epsilon = 1e-9; // metres, to suppress intersection at emission

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

struct Vec {
    double x, y, z;
    double operator[](int i) const { return i == 0 ? x : (i == 1 ? y : z); }
    Vec operator+(Vec b) const { return {x + b.x, y + b.y, z + b.z}; }
    Vec operator-(Vec b) const { return {x - b.x, y - b.y, z - b.z}; }
    Vec operator*(double t) const { return {x * t, y * t, z * t}; }
};

double dot(Vec a, Vec b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
Vec cross(Vec a, Vec b) {
    return {a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x};
}
double length(Vec a) { return std::sqrt(dot(a, a)); }
Vec unit(Vec a) { return a * (1.0 / length(a)); }

struct Triangle {
    Vec p, e, f; // vertex and two edges
    int organ;
};

struct Organ {
    bool soil;
    std::vector<Triangle> triangles;
    std::vector<double> area_cdf;
};

struct Box {
    double lo[3] = {infinity, infinity, infinity};
    double hi[3] = {-infinity, -infinity, -infinity};
    size_t left = 0, right = 0, begin = 0, end = 0;

    void extend(Vec p) {
        for (int i = 0; i < 3; ++i) {
            lo[i] = std::min(lo[i], p[i]);
            hi[i] = std::max(hi[i], p[i]);
        }
    }

    // Slab test, clipped to the current tile segment and nearest known hit.
    double entry(Vec p, Vec inv, double limit) const {
        double start = 0;
        for (int i = 0; i < 3; ++i) {
            if (std::isinf(inv[i])) {
                if (p[i] < lo[i] || p[i] > hi[i]) return infinity;
                continue;
            }
            double a = (lo[i] - p[i]) * inv[i], b = (hi[i] - p[i]) * inv[i];
            start = std::max(start, std::min(a, b));
            limit = std::min(limit, std::max(a, b));
            if (start > limit) return infinity;
        }
        return start;
    }
};

struct Scene {
    double width, depth;
    bool opaque;
    std::vector<Organ> organs;
    std::vector<Vec> sky;
    std::vector<double> initial_cdf, area_cdf, sky_cdf;
    std::vector<Triangle> tile;
    std::vector<Box> tree;

    // Retain original faces only once for emission. For intersection include
    // every periodic copy whose bounding box touches this tile.
    void add_copies(Triangle t) {
        Vec q = t.p + t.e, r = t.p + t.f;
        auto shifts = [](double a, double b, double c, double period) {
            double first = std::ceil(-std::max({a,b,c}) / period);
            double last = std::floor(1 - std::min({a,b,c}) / period);
            require(first >= INT32_MIN && last <= INT32_MAX && first <= last,
                    "invalid periodic extent");
            return std::array<int64_t,2>{int64_t(first), int64_t(last)};
        };
        auto xs = shifts(t.p.x, q.x, r.x, width);
        auto ys = shifts(t.p.y, q.y, r.y, depth);
        // Guard corrupt scale/units before attempting a huge periodic expansion.
        require(double(xs[1] - xs[0] + 1) * (ys[1] - ys[0] + 1) <= 1000000,
                "one triangle spans more than a million tile copies");
        for (auto i = xs[0]; i <= xs[1]; ++i) {
            for (auto j = ys[0]; j <= ys[1]; ++j) {
                tile.push_back({t.p + Vec{i * width, j * depth, 0}, t.e, t.f, t.organ});
            }
        }
    }

    // Median split along the longest axis of the bounding volume.
    size_t build(size_t begin, size_t end) {
        size_t id = tree.size();
        tree.emplace_back();
        Box box;
        box.begin = begin;
        box.end = end;
        for (size_t i = begin; i < end; ++i) {
            const auto& t = tile[i];
            box.extend(t.p);
            box.extend(t.p + t.e);
            box.extend(t.p + t.f);
        }
        if (end - begin > 6) {
            int axis = 0;
            for (int i = 1; i < 3; ++i)
                if (box.hi[i] - box.lo[i] > box.hi[axis] - box.lo[axis]) axis = i;
            size_t mid = begin + (end - begin) / 2;
            auto center = [axis](const Triangle& t) {
                return 3 * t.p[axis] + t.e[axis] + t.f[axis];
            };
            std::nth_element(tile.begin() + begin, tile.begin() + mid, tile.begin() + end,
                [&](const Triangle& a, const Triangle& b) { return center(a) < center(b); });
            box.left = build(begin, mid);
            box.right = build(mid, end);
        }
        tree[id] = box;
        return id;
    }

    void intersect(size_t index, Vec p, Vec d, Vec inv, double& limit, int& hit) const {
        const auto& box = tree[index];
        if (box.left) {
            size_t a = box.left, b = box.right;
            double near_a = tree[a].entry(p, inv, limit);
            double near_b = tree[b].entry(p, inv, limit);
            if (near_b < near_a) {
                std::swap(a, b);
                std::swap(near_a, near_b);
            }
            if (near_a < limit) intersect(a, p, d, inv, limit, hit);
            if (near_b < limit) intersect(b, p, d, inv, limit, hit);
            return;
        }
        // Two-sided ray/triangle intersection, barycentric coordinates.
        for (size_t i = box.begin; i < box.end; ++i) {
            const auto& t = tile[i];
            Vec h = cross(d, t.f);
            double det = dot(t.e, h);
            if (det == 0) continue;
            Vec delta = p - t.p;
            double u = dot(delta, h) / det;
            if (u < 0 || u > 1) continue;
            Vec k = cross(delta, t.e);
            double v = dot(d, k) / det;
            if (v < 0 || u + v > 1) continue;
            double distance = dot(t.f, k) / det;
            if (distance > epsilon && distance < limit) {
                limit = distance;
                hit = t.organ;
            }
        }
    }

    int ray(Vec p, Vec d) const {
        p.x -= std::floor(p.x / width) * width;
        p.y -= std::floor(p.y / depth) * depth;
        auto reciprocal = [](double x) { return x == 0 ? infinity : 1 / x; };
        Vec inv{reciprocal(d.x), reciprocal(d.y), reciprocal(d.z)};
        auto boundary = [](double x, double step, double inv, double side) {
            return std::isinf(inv) ? infinity : ((step < 0 ? 0 : side) - x) * inv;
        };
        for (int k = 0; k < 10000000; ++k) {
            if ((d.z < 0 && p.z < tree[0].lo[2] - epsilon) ||
                (d.z > 0 && p.z > tree[0].hi[2] + epsilon)) return -1;
            double tx = boundary(p.x, d.x, inv.x, width);
            double ty = boundary(p.y, d.y, inv.y, depth);
            double t = std::min(tx, ty);
            double limit = t + epsilon;
            int hit = -1;
            intersect(0, p, d, inv, limit, hit);
            if (hit >= 0 || std::isinf(t)) return hit;
            p = p + d * t;
            if (tx <= ty) p.x = d.x < 0 ? width : 0;
            if (ty <= tx) p.y = d.y < 0 ? depth : 0;
        }
        throw std::runtime_error("grazing ray exceeded the periodic traversal bound");
    }
};

template<class T> T read_value(std::ifstream& in) {
    T value;
    in.read(reinterpret_cast<char*>(&value), sizeof(T));
    require(bool(in), "truncated scene");
    return value;
}

double scalar(std::ifstream& in) {
    double value = read_value<double>(in);
    require(std::isfinite(value), "non-finite scene value");
    return value;
}
Vec point(std::ifstream& in) { return {scalar(in), scalar(in), scalar(in)}; }

bool same_area(double a, double b) {
    return std::abs(a - b) <= 1e-10 + 1e-5 * std::max(a, b);
}

Scene load_scene(const char* path, bool opaque) {
    static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559);
    uint16_t endian = 1;
    require(*reinterpret_cast<unsigned char*>(&endian) == 1, "requires little-endian host");
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    require(bool(in), "cannot open scene");
    std::streamoff bytes = in.tellg();
    in.seekg(0);
    auto magic = read_value<std::array<char,8>>(in);
    require(std::string(magic.data(), 8) == "ALMC0001", "unknown scene format");
    auto n = read_value<int32_t>(in), m = read_value<int32_t>(in), k = read_value<int32_t>(in);
    require(n > 0 && m > 0 && k > 0 && bytes == 36 + 24LL*n + 76LL*m + 32LL*k,
            "invalid scene counts or file size");
    Scene scene;
    scene.opaque = opaque;
    scene.width = scalar(in);
    scene.depth = scalar(in);
    require(scene.width > 0 && scene.depth > 0 && std::isfinite(scene.width * scene.depth),
            "invalid tile dimensions");
    scene.organs.resize(n);
    std::vector<double> areas;
    std::unordered_set<int32_t> ids;
    double initial = 0, area = 0, ground = 0, flux = 0;
    for (auto& organ : scene.organs) {
        require(ids.insert(read_value<int32_t>(in)).second, "duplicate node ID");
        int soil = read_value<int32_t>(in);
        require(soil == 0 || soil == 1, "invalid soil flag");
        organ.soil = soil == 1;
        double q = scalar(in), a = scalar(in);
        require(q >= 0 && a >= 0, "negative initial energy or area");
        scene.initial_cdf.push_back(initial += q);
        areas.push_back(a);
    }
    require(initial > 0 && std::isfinite(initial), "invalid initial energy");
    double ground_z = infinity, top_soil = -infinity, bottom_plant = infinity;
    for (int i = 0; i < m; ++i) {
        int id = read_value<int32_t>(in);
        require(id >= 0 && id < n, "invalid face index");
        Vec p = point(in), q = point(in), r = point(in);
        if (opaque) {
            if (scene.organs[id].soil)
                top_soil = std::max({top_soil, p.z, q.z, r.z});
            else
                bottom_plant = std::min({bottom_plant, p.z, q.z, r.z});
        }
        Triangle t{p, q - p, r - p, id};
        double a = 0.5 * length(cross(t.e, t.f));
        require(std::isfinite(a), "invalid triangle");
        if (a == 0) continue;
        auto& organ = scene.organs[id];
        if (organ.soil) {
            if (std::isinf(ground_z)) ground_z = p.z;
            for (double z : {p.z, q.z, r.z})
                require(std::abs(z - ground_z) <= 1e-7, "expected flat horizontal pavement");
        }
        organ.area_cdf.push_back(a + (organ.area_cdf.empty() ? 0 : organ.area_cdf.back()));
        organ.triangles.push_back(t);
        scene.add_copies(t);
    }
    require(!opaque || bottom_plant > top_soil,
            "opaque pavement must be strictly below every plant vertex");
    for (int i = 0; i < n; ++i) {
        const auto& o = scene.organs[i];
        double a = o.area_cdf.empty() ? 0 : o.area_cdf.back();
        require(same_area(a, areas[i]), "organ area differs from mesh");
        require(a > 0 || scene.initial_cdf[i] == (i ? scene.initial_cdf[i-1] : 0),
                "positive energy on zero-area organ");
        if (o.soil) ground += a;
        // An opaque ground element has one emitting face, vegetation has two.
        scene.area_cdf.push_back(area += (opaque && o.soil ? 0.5 * a : a));
    }
    require(std::isfinite(area) && ground > 0 && same_area(ground, scene.width * scene.depth),
            "requires a fully paved horizontal plot");
    for (int i = 0; i < k; ++i) {
        Vec d = point(in);
        double w = scalar(in);
        require(d.z > 0 && std::abs(length(d) - 1) < 1e-5 && w >= 0,
                "invalid sky direction or weight");
        scene.sky.push_back(unit(d));
        scene.sky_cdf.push_back(flux += w);
    }
    require(flux > 0 && std::isfinite(flux), "invalid sky flux");
    scene.build(0, scene.tile.size());
    return scene;
}

struct Sampler {
    std::mt19937_64 generator;

    // Midpoints ensure both endpoints are excluded.
    double uniform() { return (double(generator() >> 12) + 0.5) * 0x1p-52; }

    size_t draw(const std::vector<double>& cdf) {
        double x = std::min(uniform() * cdf.back(), std::nextafter(cdf.back(), 0.0));
        return std::upper_bound(cdf.begin(), cdf.end(), x) - cdf.begin();
    }

    Vec lambert(Vec n) {
        // Normalizing a uniform sphere sample plus the normal yields density
        // cos(theta)/pi on the chosen side. Both faces are equally probable.
        double z = 2 * uniform() - 1, phi = 2 * pi * uniform(), r = std::sqrt(1 - z*z);
        Vec v{r * std::cos(phi), r * std::sin(phi), z};
        return unit(v + n * (uniform() < 0.5 ? 1 : -1));
    }

    int scatter(const Scene& scene, int index) {
        const auto& organ = scene.organs[index];
        const auto& f = organ.triangles[draw(organ.area_cdf)];
        double a = std::sqrt(uniform()), b = uniform();
        Vec p = f.p + f.e * (a * (1 - b)) + f.f * (a * b);
        if (scene.opaque && organ.soil) {
            // Fold both cosine lobes into the upward hemisphere. Winding is arbitrary.
            Vec d = lambert({0,0,1});
            d.z = std::abs(d.z);
            return scene.ray(p, d);
        }
        return scene.ray(p, lambert(unit(cross(f.e, f.f))));
    }

    // Independent first contact at fixed directional irradiance, without any
    // raster or object weights. The plot is periodic and paved underneath.
    int first_hit(const Scene& scene) {
        Vec p{uniform() * scene.width, uniform() * scene.depth, scene.tree[0].hi[2] + 1};
        int j = scene.ray(p, scene.sky[draw(scene.sky_cdf)] * -1);
        require(j >= 0, "primary ray missed the pavement");
        return j;
    }
};

using Stats = std::array<double,12>;

// Record incidence, including order zero, in both bands at once.
void follow(const Scene& scene, Sampler& s, int j, double* totals, double* first_bounce) {
    double nir = 1, par = 1;
    // The uncounted tail is at most 0.9^220 / (1 - 0.9) per unit input.
    for (int order = 0; j >= 0 && order < 220; ++order) {
        totals[0] += nir;
        totals[1] += nir * scene.organs[j].soil;
        totals[2] += par;
        totals[3] += par * scene.organs[j].soil;
        if (order == 1 && first_bounce) *first_bounce += nir;
        if (scene.opaque && scene.organs[j].soil) {
            nir *= 0.30;
            par *= 0.10;
        } else {
            nir *= 0.9;
            par *= 0.15;
        }
        j = s.scatter(scene, j);
    }
}

Stats batch(const Scene& scene, int paths, uint64_t seed) {
    Sampler s{std::mt19937_64(seed)};
    Sampler sky{std::mt19937_64(seed ^ (1ULL << 63))};
    Stats out{};
    for (int i = 0; i < paths; ++i) {
        follow(scene, s, int(s.draw(scene.initial_cdf)), out.data(), &out[4]);
        // Uniform radiance gives escape = open boundary area / emitting area.
        // For opaque ground only the sky boundary is open.
        out[5] += s.scatter(scene, int(s.draw(scene.area_cdf))) < 0;
        int hit = s.first_hit(scene);
        out[6] += !scene.organs[hit].soil;
        // Use the independent top ray, then a separate random stream for
        // all later bounces. This chain never consults the raster energies.
        follow(scene, sky, hit, out.data() + 8, nullptr);
        // Aligned unit squares separated by one metre. The source emits 60 W.
        Vec d = s.lambert({0,0,1});
        if (d.z < 0 && std::abs(s.uniform() - 0.5 - d.x/d.z) < 0.5 &&
                       std::abs(s.uniform() - 0.5 - d.y/d.z) < 0.5) out[7] += 60;
    }
    for (auto& x : out) x /= paths;
    return out;
}

template<class T> T number(const char* s) {
    T value;
    const char* end = s + std::char_traits<char>::length(s);
    auto parsed = std::from_chars(s, end, value);
    require(parsed.ec == std::errc{} && parsed.ptr == end, "invalid integer argument");
    return value;
}
} // namespace

int main(int argc, char** argv) {
    try {
        require(argc == 6 || (argc == 7 && std::string(argv[6]) == "opaque"),
                "usage: trace input.bin batches paths_per_batch threads seed [opaque]");
        int batches = number<int>(argv[2]), paths = number<int>(argv[3]);
        int workers = number<int>(argv[4]);
        uint64_t seed = number<uint64_t>(argv[5]);
        require(batches > 0 && paths > 0 && workers > 0, "counts must be positive");
        Scene scene = load_scene(argv[1], argc == 7);
        std::cout << std::setprecision(17)
                  << "batch,n,nir_total,nir_soil,par_total,par_soil,nir_first_bounce,"
                     "escape_uniform,first_veg,square_W,sky_nir_total,sky_nir_soil,"
                     "sky_par_total,sky_par_soil\n";
        // Per-batch seeds and ordered reduction make output independent of threads.
        for (int i = 0; i < batches; ) {
            int count = std::min(workers, batches - i);
            std::vector<std::future<Stats>> group;
            for (int j = 0; j < count; ++j) {
                group.push_back(std::async(std::launch::async, batch, std::cref(scene),
                                           paths, seed + 73479ULL * (i + j)));
            }
            for (auto& result : group) {
                auto values = result.get();
                std::cout << i++ << ',' << paths;
                for (auto x : values) std::cout << ',' << x;
                std::cout << '\n';
            }
        }
    } catch (const std::exception& e) {
        std::cerr << "trace: " << e.what() << '\n';
        return 1;
    }
}
