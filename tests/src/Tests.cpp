#define _USE_MATH_DEFINES
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include "catch_amalgamated.hpp"
#include "src/ptp.h"
#include <iostream>

constexpr double tol = 1e-10;

static double _pow(double base, int exp)
{
	double result = 1.;
	for (;;)
	{
		if (exp & 1)
			result *= base;
		exp >>= 1;
		if (!exp)
			break;
		base *= base;
	}

	return result;
}

static const std::vector<Eigen::Vector2d> regularPolygon(const int nv) {
	std::vector<Eigen::Vector2d> polygon;
	polygon.reserve(nv);
	const double halfTheta = M_PI / nv;
	const double r = pow(2. * sin(halfTheta), -1.);
	for (int i{}; i < nv; ++i)
		polygon.emplace_back(r * cos(2 * i * halfTheta), r * sin(2 * i * halfTheta));
	return polygon;
}

static double regPolyInertia(const int nv) {
	const double cot = cos(M_PI / nv) / sin(M_PI / nv);
	return nv / 96. * cot * (1 + 3 * cot * cot);
}

static Eigen::Matrix3d regPolyInertiaTensor(const int nv) {
	Eigen::Matrix3d I = Eigen::Matrix3d::Zero();
	const double i = regPolyInertia(nv);
	I(0, 0) = I(1, 1) = .5 * i;
	I(2, 2) = i;
	return I;
}

static double regPolyArea(const int nv) {
	return nv * .25 * cos(M_PI / nv) / sin(M_PI / nv);
}

static double regPolyDiameter(const int nv) {
	const int halfway = nv / 2;
	const double halfTheta = M_PI / nv;
	const double r = pow(2. * sin(halfTheta), -1.);
	return r * sqrt(_pow(cos(halfway * halfTheta * 2) - 1, 2) + _pow(sin(halfway * halfTheta * 2), 2));
}

TEST_CASE("Polygon2D") {
	std::stringstream ss;
	for (int nv = 3, max = 15; nv <= max; ++nv) {
		ss << nv << "-gon"; 
		SECTION(ss.str()) {
			const auto poly = regularPolygon(nv);
			SECTION("Diameter") {
				REQUIRE_THAT(ptp::Polygon2D::Diameter(poly), Catch::Matchers::WithinAbs(regPolyDiameter(nv), tol));
			}
			SECTION("Monomial Integrals") {
				const auto monInts = ptp::Polygon2D::MonomialIntegrals(poly, 2);
				REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(regPolyArea(nv), tol)); 
				REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(0.0, tol));
				const double sqInts = .5 * regPolyInertia(nv); 
				REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(sqInts, tol)); 
				REQUIRE_THAT(monInts[4], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[5], Catch::Matchers::WithinAbs(sqInts, tol)); 
			}
		}
		ss.str("");
	}
}

TEST_CASE("Orders outside of the quadrature tables") {
	const std::vector<Eigen::Vector2d> square{ {0., 0.}, {1., 0.}, {1., 1.}, {0., 1.} };
	REQUIRE_NOTHROW(ptp::Polygon2D::MonomialIntegrals(square, 61));
	REQUIRE_THROWS_AS(ptp::Polygon2D::MonomialIntegrals(square, 62), std::out_of_range);
}

TEST_CASE("Unique sides with hanging nodes") {
	for (int n = 0; n < 10; ++n) {
		// Unit square with n hanging nodes on the bottom side
		std::vector<Eigen::Vector2d> square{ {0., 0.} };
		for (int i = 1; i <= n; ++i)
			square.emplace_back(i / (n + 1.), 0.);
		square.emplace_back(1., 0.);
		square.emplace_back(1., 1.);
		square.emplace_back(0., 1.);
		REQUIRE(ptp::Polygon2D::UniqueSides(square).size() == 4);
	}
}

static const Eigen::Matrix3d RodriguesTensor(const Eigen::Vector3d& axis, const double angleInRadians) {
	Eigen::Matrix3d skewTheta;
	skewTheta << 0, -axis[2], axis[1], axis(2), 0, -axis(0), -axis(1), axis(0), 0.0;
	skewTheta *= angleInRadians;
	const double h1 = sin(angleInRadians) / angleInRadians;
	const double h2 = 0.5 * _pow(sin(0.5 * angleInRadians) / (.5 * angleInRadians), 2);
	return Eigen::Matrix3d::Identity() + h1 * skewTheta + h2 * skewTheta * skewTheta;
}

static std::vector<Eigen::Vector3d> regularPolygon3d(const int nv) {
	std::vector<Eigen::Vector3d> polygon;
	polygon.reserve(nv);
	const double halfTheta = M_PI / nv;
	const double r = pow(2. * sin(halfTheta), -1.);
	for (int i{}; i < nv; ++i)
		polygon.emplace_back(r * cos(2 * i * halfTheta), r * sin(2 * i * halfTheta), 0.0);
	return polygon;
}

TEST_CASE("Polygon3D") {
	std::stringstream ss;
	const Eigen::Vector3d translation(1., 2., 3.);
	const Eigen::Matrix3d Q = RodriguesTensor(Eigen::Vector3d(sqrt(2.) * .5, sqrt(2.) * .5, 0.), M_PI_4);
	for (int nv = 3, max = 15; nv <= max; ++nv) {
		ss << nv << "-gon";
		SECTION(ss.str()) {
			auto poly = regularPolygon3d(nv);
			Eigen::Matrix3d I = regPolyInertiaTensor(nv);
			const double area = regPolyArea(nv);
			const double diameter = regPolyDiameter(nv);
			SECTION("No Transformation") {
				SECTION("Diameter") {
					REQUIRE_THAT(ptp::Polygon3D::Diameter(poly), Catch::Matchers::WithinAbs(diameter, tol));
				}
				SECTION("Monomial Integrals") {
					const auto monInts = ptp::Polygon3D::MonomialIntegrals(poly, 2);
					REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(area, tol));
					REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(0.0, tol));
					REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(0.0, tol));
					REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(0.0, tol));
					REQUIRE_THAT(monInts[5], Catch::Matchers::WithinAbs(0.0, tol));
					REQUIRE_THAT(monInts[6], Catch::Matchers::WithinAbs(0.0, tol));
					REQUIRE_THAT(monInts[8], Catch::Matchers::WithinAbs(0.0, tol));
					REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
					REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
					REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
				}
			}
			
			SECTION("Translation") {
				ptp::Transform::TranslateVertices(poly, translation);
				I += area * (translation.dot(translation) * Eigen::Matrix3d::Identity() - translation * translation.transpose());

				SECTION("Diameter") {
					REQUIRE_THAT(ptp::Polygon3D::Diameter(poly), Catch::Matchers::WithinAbs(diameter, tol));
				}				
				SECTION("Monomial Integrals") {
					const auto monInts = ptp::Polygon3D::MonomialIntegrals(poly, 2);
					REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(area, tol));
					REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(translation(0) * area, tol));
					REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(translation(1) * area, tol));
					REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(translation(2) * area, tol));
					REQUIRE_THAT(I(0, 1), Catch::Matchers::WithinAbs(-monInts[5], tol));
					REQUIRE_THAT(I(0, 2), Catch::Matchers::WithinAbs(-monInts[6], tol));
					REQUIRE_THAT(I(1, 2), Catch::Matchers::WithinAbs(-monInts[8], tol));
					REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
					REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
					REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
				}
			}
			SECTION("Rotation") {
				ptp::Transform::RotateVertices(poly, Q);
				I = Q * I * Q.transpose();

				SECTION("Diameter") {
					REQUIRE_THAT(ptp::Polygon3D::Diameter(poly), Catch::Matchers::WithinAbs(diameter, tol));
				}
				SECTION("Monomial Integrals") {
					const auto monInts = ptp::Polygon3D::MonomialIntegrals(poly, 2);
					REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(area, tol));
					REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(0.0, tol));
					REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(0.0, tol));
					REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(0.0, tol));
					REQUIRE_THAT(I(0, 1), Catch::Matchers::WithinAbs(-monInts[5], tol));
					REQUIRE_THAT(I(0, 2), Catch::Matchers::WithinAbs(-monInts[6], tol));
					REQUIRE_THAT(I(1, 2), Catch::Matchers::WithinAbs(-monInts[8], tol));
					REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
					REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
					REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
				}

			}
			SECTION("Translation and Rotation") {
				ptp::Transform::TranslateVertices(poly, translation);
				I += area * (translation.dot(translation) * Eigen::Matrix3d::Identity() - translation * translation.transpose());
				ptp::Transform::RotateVertices(poly, Q);
				I = Q * I * Q.transpose();
				const Eigen::Vector3d CG = Q * translation;

				SECTION("Diameter") {
					REQUIRE_THAT(ptp::Polygon3D::Diameter(poly), Catch::Matchers::WithinAbs(diameter, tol));
				}
				SECTION("Monomial Integrals") {
					const auto monInts = ptp::Polygon3D::MonomialIntegrals(poly, 2);
					REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(area, tol));
					REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(CG(0) * area, tol));
					REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(CG(1) * area, tol));
					REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(CG(2) * area, tol));
					REQUIRE_THAT(I(0, 1), Catch::Matchers::WithinAbs(-monInts[5], tol));
					REQUIRE_THAT(I(0, 2), Catch::Matchers::WithinAbs(-monInts[6], tol));
					REQUIRE_THAT(I(1, 2), Catch::Matchers::WithinAbs(-monInts[8], tol));
					REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
					REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
					REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
				}
			}
		}
		ss.str("");
	}
}

TEST_CASE("Polygon3D Normal") {
	const Eigen::Vector3d up(0., 0., 1.);
	SECTION("First three vertices are collinear") {
		const std::vector<Eigen::Vector3d> square{ {0., 0., 2.}, {.5, 0., 2.}, {1., 0., 2.}, {1., 1., 2.}, {0., 1., 2.} };
		REQUIRE((ptp::Polygon3D::Normal(square) - up).norm() < tol);
		REQUIRE_THAT(ptp::Polygon3D::MonomialIntegrals(square, 0)[0], Catch::Matchers::WithinAbs(1., tol));
	}
	SECTION("L-shape, starting from every vertex") {
		std::vector<Eigen::Vector3d> polygon{ {0., 0., 0.}, {2., 0., 0.}, {2., 1., 0.}, {1., 1., 0.}, {1., 2., 0.}, {0., 2., 0.} };
		for (size_t i = 0; i < polygon.size(); ++i) {
			REQUIRE((ptp::Polygon3D::Normal(polygon) - up).norm() < tol);
			REQUIRE_THAT(ptp::Polygon3D::MonomialIntegrals(polygon, 0)[0], Catch::Matchers::WithinAbs(3., tol));
			std::rotate(polygon.begin(), polygon.begin() + 1, polygon.end());
		}
	}
}

struct Polyhedron {
	std::vector<Eigen::Vector3d> vertices;
	std::vector<std::vector<size_t>> faces;
};

static Polyhedron cuboid(const double dx, const double dy, const double dz) {
	const double hdx = .5 * dx, hdy = .5 * dy, hdz = .5 * dz;
	Polyhedron poly;
	
	poly.vertices.reserve(8);
	poly.vertices.emplace_back(-hdx, -hdy, -hdz);
	poly.vertices.emplace_back(+hdx, -hdy, -hdz);
	poly.vertices.emplace_back(+hdx, +hdy, -hdz);
	poly.vertices.emplace_back(-hdx, +hdy, -hdz);
	poly.vertices.emplace_back(-hdx, -hdy, +hdz);
	poly.vertices.emplace_back(+hdx, -hdy, +hdz);
	poly.vertices.emplace_back(+hdx, +hdy, +hdz);
	poly.vertices.emplace_back(-hdx, +hdy, +hdz);

	poly.faces.reserve(6);
	poly.faces.push_back({0, 4, 7, 3}); // -x
	poly.faces.push_back({1, 2, 6, 5}); // +x
	poly.faces.push_back({0, 1, 5, 4}); // -y
	poly.faces.push_back({2, 3, 7, 6}); // +y
	poly.faces.push_back({0, 3, 2, 1}); // -z
	poly.faces.push_back({4, 5, 6, 7}); // +z

	return poly;
};
static Eigen::Matrix3d cuboidInertiaTensor(const double dx, const double dy, const double dz) {
	Eigen::Matrix3d I = Eigen::Matrix3d::Zero();
	const double vol_12 = dx * dy * dz / 12.;
	I(0, 0) = vol_12 * (_pow(dy,2) + _pow(dz,2));
	I(1, 1) = vol_12 * (_pow(dx,2) + _pow(dz,2));
	I(2, 2) = vol_12 * (_pow(dx,2) + _pow(dy,2));
	return I;
}

// Integral of x^n over [a, b]
static double powerIntegral(const double a, const double b, const int n) {
	return (_pow(b, n + 1) - _pow(a, n + 1)) / (n + 1);
}

// Integral of x^i y^j over an L-shape: [1, 3] x [2, 3] and [1, 2] x [3, 5]
static double lShapeIntegral(const int i, const int j) {
	return powerIntegral(1., 3., i) * powerIntegral(2., 3., j) + powerIntegral(1., 2., i) * powerIntegral(3., 5., j);
}

// The loops below follow the monomial order: by total order, then by decreasing exponent of x, then of y.
TEST_CASE("Higher order integrals") {
	constexpr double relTol = 1e-10;
	const std::vector<Eigen::Vector2d> rectangle{ {1., 2.}, {3., 2.}, {3., 5.}, {1., 5.} };
	const std::vector<Eigen::Vector2d> lShape{ {1., 2.}, {3., 2.}, {3., 3.}, {2., 3.}, {2., 5.}, {1., 5.} };
	SECTION("Polygon2D") {
		const int maxOrder = 40;
		const auto rectangleInts = ptp::Polygon2D::MonomialIntegrals(rectangle, maxOrder);
		const auto lShapeInts = ptp::Polygon2D::MonomialIntegrals(lShape, maxOrder);
		size_t alpha = 0;
		for (int k = 0; k <= maxOrder; ++k)
			for (int i = k; i >= 0; --i, ++alpha) {
				const int j = k - i;
				REQUIRE_THAT(rectangleInts[alpha], Catch::Matchers::WithinRel(powerIntegral(1., 3., i) * powerIntegral(2., 5., j), relTol));
				REQUIRE_THAT(lShapeInts[alpha], Catch::Matchers::WithinRel(lShapeIntegral(i, j), relTol));
			}
		REQUIRE(alpha == rectangleInts.size());
	}
	SECTION("Polygon3D") {
		// L-shape on the plane z = 1 + x / 2
		const int maxOrder = 12;
		std::vector<Eigen::Vector3d> polygon;
		for (const auto& v : lShape)
			polygon.emplace_back(v(0), v(1), 1. + .5 * v(0));
		const double jacobian = sqrt(1.25);
		const auto ints = ptp::Polygon3D::MonomialIntegrals(polygon, maxOrder);
		size_t alpha = 0;
		for (int k = 0; k <= maxOrder; ++k)
			for (int i = k; i >= 0; --i)
				for (int j = k - i; j >= 0; --j, ++alpha) {
					// Binomial expansion of z^l
					const int l = k - i - j;
					double expected = 0., binomial = 1.;
					for (int m = 0; m <= l; ++m) {
						expected += binomial * _pow(.5, m) * lShapeIntegral(i + m, j);
						binomial *= (l - m) / (m + 1.);
					}
					REQUIRE_THAT(ints[alpha], Catch::Matchers::WithinRel(jacobian * expected, relTol));
				}
		REQUIRE(alpha == ints.size());
	}
	SECTION("Polyhedron") {
		// Box [1, 3] x [2, 5] x [1, 2]
		const int maxOrder = 12;
		Polyhedron box = cuboid(2., 3., 1.);
		ptp::Transform::TranslateVertices(box.vertices, Eigen::Vector3d(2., 3.5, 1.5));
		const auto ints = ptp::Polyhedron::MonomialIntegrals(box.vertices, box.faces, maxOrder);
		size_t alpha = 0;
		for (int k = 0; k <= maxOrder; ++k)
			for (int i = k; i >= 0; --i)
				for (int j = k - i; j >= 0; --j, ++alpha)
					REQUIRE_THAT(ints[alpha], Catch::Matchers::WithinRel(powerIntegral(1., 3., i) * powerIntegral(2., 5., j) * powerIntegral(1., 2., k - i - j), relTol));
		REQUIRE(alpha == ints.size());
	}
}

// Every returned line must contain its share of the boundary, and be positive on the inner side.
static void checkLines(const std::vector<Eigen::Vector3d>& lines, const std::vector<Eigen::Vector2d>& vertices, const Eigen::Vector2d& inside) {
	for (const auto& line : lines) {
		int count = 0;
		for (const auto& v : vertices)
			count += std::abs(line(0) + line(1) * v(0) + line(2) * v(1)) < tol;
		REQUIRE(count >= 2);
		REQUIRE(line(0) + line(1) * inside(0) + line(2) * inside(1) > tol);
	}
}

TEST_CASE("Line and plane equations") {
	SECTION("Unique sides") {
		const std::vector<Eigen::Vector2d> rectangle{ {1., 2.}, {3., 2.}, {3., 5.}, {1., 5.} };
		const auto sides = ptp::Polygon2D::UniqueSides(rectangle);
		REQUIRE(sides.size() == 4);
		checkLines(sides, rectangle, Eigen::Vector2d(2., 3.));
	}
	SECTION("Unique reentrant sides") {
		const std::vector<Eigen::Vector2d> polygon{ {1., 1.}, {3., 1.}, {3., 2.}, {2., 2.}, {2., 3.}, {1., 3.} };
		const auto sides = ptp::Polygon2D::UniqueReentrantSides(polygon);
		REQUIRE(sides.size() == 2);
		checkLines(sides, polygon, Eigen::Vector2d(1.5, 1.5));
	}
	SECTION("Planes") {
		Polyhedron brick = cuboid(1., 2., 3.);
		const Eigen::Vector3d center(4., 5., 6.);
		ptp::Transform::TranslateVertices(brick.vertices, center);
		for (const auto& face : brick.faces) {
			const auto vertices = ptp::Polygon3D::GetVertices(brick.vertices, face);
			const Eigen::Vector4d plane = ptp::Polygon3D::PlaneEquation(vertices);
			for (const auto& v : vertices)
				REQUIRE_THAT(plane(0) + plane.tail<3>().dot(v), Catch::Matchers::WithinAbs(0., tol));
			REQUIRE(plane(0) + plane.tail<3>().dot(center) > tol);
		}
		const auto planes = ptp::Polyhedron::UniquePlanes(brick.vertices, brick.faces);
		REQUIRE(planes.size() == 6);
		for (const auto& plane : planes)
			REQUIRE(plane(0) + plane.tail<3>().dot(center) > tol);
	}
}

static Polyhedron icosahedron() {
	Polyhedron poly;

	poly.vertices.reserve(12);
	poly.vertices.emplace_back(0.288675134594813, 0.5, -0.75576131407617);
	poly.vertices.emplace_back(0.288675134594813, -0.5, -0.75576131407617);
	poly.vertices.emplace_back(0.934172358962715, 0, -0.178411044886545);
	poly.vertices.emplace_back(-0.577350269189625, 0, -0.75576131407617);
	poly.vertices.emplace_back(0.467086179481358, 0.809016994374945, 0.178411044886545);
	poly.vertices.emplace_back(-0.467086179481358, 0.809016994374945, -0.178411044886545);
	poly.vertices.emplace_back(0.467086179481358, -0.809016994374945, 0.178411044886545);
	poly.vertices.emplace_back(-0.467086179481358, -0.809016994374945, -0.178411044886545);
	poly.vertices.emplace_back(0.577350269189625, 0, 0.75576131407617);
	poly.vertices.emplace_back(-0.934172358962715, 0, 0.178411044886545);
	poly.vertices.emplace_back(-0.288675134594813, 0.5, 0.75576131407617);
	poly.vertices.emplace_back(-0.288675134594813, -0.5, 0.75576131407617);

	poly.faces.reserve(20);
	poly.faces.push_back({ 0, 5, 4 });
	poly.faces.push_back({ 0, 3, 5 });
	poly.faces.push_back({ 0, 4, 2 });
	poly.faces.push_back({ 0, 2, 1 });
	poly.faces.push_back({ 0, 1, 3 });
	poly.faces.push_back({ 1, 2, 6 });
	poly.faces.push_back({ 1, 7, 3 });
	poly.faces.push_back({ 1, 6, 7 });
	poly.faces.push_back({ 2, 4, 8 });
	poly.faces.push_back({ 2, 8, 6 });
	poly.faces.push_back({ 3, 9, 5 });
	poly.faces.push_back({ 3, 7, 9 });
	poly.faces.push_back({ 4, 5, 10 });
	poly.faces.push_back({ 4, 10, 8 });
	poly.faces.push_back({ 5, 9, 10 });
	poly.faces.push_back({ 6, 8, 11 });
	poly.faces.push_back({ 6, 11, 7 });
	poly.faces.push_back({ 7, 11, 9 });
	poly.faces.push_back({ 9, 11, 10 });
	poly.faces.push_back({ 8, 10, 11 });

	return poly;
}
static double icosahedronVolume() {
	return 5. * (3. + sqrt(5.)) / 12.;
}
static Eigen::Matrix3d icosahedronInertiaTensor() {
	return _pow((1. + sqrt(5.)) * .5, 2) * .1 * icosahedronVolume() * Eigen::Matrix3d::Identity();
}
static double icosahedronDiameter() {
	return sqrt((5. + sqrt(5.)) * .5);
}

static Polyhedron dodecahedron() {
	Polyhedron poly;
	
	poly.vertices.reserve(20);
	poly.vertices.emplace_back(0.5, 0.688190960235587, -1.1135163644116);
	poly.vertices.emplace_back(-0.5, 0.688190960235587, -1.1135163644116);
	poly.vertices.emplace_back(0.809016994374947, 1.1135163644116, -0.262865556059566);
	poly.vertices.emplace_back(0.809016994374947, -0.262865556059566, -1.1135163644116);
	poly.vertices.emplace_back(-0.809016994374947, 1.1135163644116, -0.262865556059566);
	poly.vertices.emplace_back(-0.809016994374947, -0.262865556059566, -1.1135163644116);
	poly.vertices.emplace_back(0, 1.37638192047117, 0.262865556059567);
	poly.vertices.emplace_back(0, -0.850650808352042, -1.1135163644116);
	poly.vertices.emplace_back(1.30901699437494, 0.425325404176019, 0.262865556059566);
	poly.vertices.emplace_back(1.30901699437494, -0.425325404176019, -0.262865556059566);
	poly.vertices.emplace_back(-1.30901699437494, 0.425325404176019, 0.262865556059566);
	poly.vertices.emplace_back(-1.30901699437494, -0.425325404176019, -0.262865556059566);
	poly.vertices.emplace_back(0, 0.850650808352042, 1.1135163644116);
	poly.vertices.emplace_back(0, -1.37638192047117, -0.262865556059567);
	poly.vertices.emplace_back(0.809016994374947, 0.262865556059566, 1.1135163644116);
	poly.vertices.emplace_back(-0.809016994374947, 0.262865556059566, 1.1135163644116);
	poly.vertices.emplace_back(0.809016994374947, -1.1135163644116, 0.262865556059566);
	poly.vertices.emplace_back(-0.809016994374947, -1.1135163644116, 0.262865556059566);
	poly.vertices.emplace_back(0.5, -0.688190960235587, 1.1135163644116);
	poly.vertices.emplace_back(-0.5, -0.688190960235587, 1.1135163644116);
	
	poly.faces.reserve(12);
	poly.faces.push_back({ 0, 3, 7, 5, 1 });
	poly.faces.push_back({ 0, 1, 4, 6, 2 });
	poly.faces.push_back({ 0, 2, 8, 9, 3 });
	poly.faces.push_back({ 1, 5, 11, 10, 4 });
	poly.faces.push_back({ 5, 7, 13, 17, 11 });
	poly.faces.push_back({ 3, 9, 16, 13, 7 });
	poly.faces.push_back({ 2, 6, 12, 14, 8 });
	poly.faces.push_back({ 4, 10, 15, 12, 6 });
	poly.faces.push_back({ 10, 11, 17, 19, 15 });
	poly.faces.push_back({ 8, 14, 18, 16, 9 });
	poly.faces.push_back({ 13, 16, 18, 19, 17 });
	poly.faces.push_back({ 12, 15, 19, 18, 14 });

	return poly;
}
static double dodecahedronVolume() {
	return (15. + 7. * sqrt(5.)) * .25;
}
static double dodecahedronDiameter() {
	return sqrt(3.) * (1. + sqrt(5.)) * .5;
}
static Eigen::Matrix3d dodecahedronInertiaTensor() {
	return (39. * (1. + sqrt(5.)) * .5 + 28.) / 150. * dodecahedronVolume() * Eigen::Matrix3d::Identity();
}

TEST_CASE("Polyhedra") {
	SECTION("Cube") {
		const double dx = 1., dy = 1., dz = 1.;
		Polyhedron cube = cuboid(dx, dy, dz);
		Eigen::Matrix3d I = cuboidInertiaTensor(dx, dy, dz);
		const Eigen::Vector3d translation(1., 2., 3.);
		const Eigen::Matrix3d Q = RodriguesTensor(Eigen::Vector3d(sqrt(2.) * .5, sqrt(2.) * .5, 0.), M_PI / 6);
		const double diameter = sqrt(_pow(dx, 2) + _pow(dy, 2) + _pow(dz, 2));
		const double vol = dx * dy * dz;
		SECTION("No Transformation") {
			SECTION("Diameter") {
				REQUIRE_THAT(ptp::Polyhedron::Diameter(cube.vertices), Catch::Matchers::WithinAbs(diameter, tol));
			}
			SECTION("Monomial Integrals") {
				const auto monInts = ptp::Polyhedron::MonomialIntegrals(cube.vertices, cube.faces, 2);
				REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(vol, tol));
				REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[5], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[6], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[8], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
				REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
				REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
			}
		}
		SECTION("Translation") {
			ptp::Transform::TranslateVertices(cube.vertices, translation);
			I += vol * (translation.dot(translation) * Eigen::Matrix3d::Identity() - translation * translation.transpose());
			SECTION("Diameter") {
				REQUIRE_THAT(ptp::Polyhedron::Diameter(cube.vertices), Catch::Matchers::WithinAbs(diameter, tol));
			}
			SECTION("Monomial Integrals") {
				const auto monInts = ptp::Polyhedron::MonomialIntegrals(cube.vertices, cube.faces, 2);
				REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(vol, tol));
				REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(translation(0) * vol, tol));
				REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(translation(1) * vol, tol));
				REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(translation(2) * vol, tol));
				REQUIRE_THAT(I(0, 1), Catch::Matchers::WithinAbs(-monInts[5], tol));
				REQUIRE_THAT(I(0, 2), Catch::Matchers::WithinAbs(-monInts[6], tol));
				REQUIRE_THAT(I(1, 2), Catch::Matchers::WithinAbs(-monInts[8], tol));
				REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
				REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
				REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
			}
		}
		SECTION("Rotation") {
			ptp::Transform::RotateVertices(cube.vertices, Q);
			I = Q * I * Q.transpose();

			SECTION("Diameter") {
				REQUIRE_THAT(ptp::Polyhedron::Diameter(cube.vertices), Catch::Matchers::WithinAbs(diameter, tol));
			}
			SECTION("Monomial Integrals") {
				const auto monInts = ptp::Polyhedron::MonomialIntegrals(cube.vertices, cube.faces, 2);
				REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(vol, tol));
				REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(I(0, 1), Catch::Matchers::WithinAbs(-monInts[5], tol));
				REQUIRE_THAT(I(0, 2), Catch::Matchers::WithinAbs(-monInts[6], tol));
				REQUIRE_THAT(I(1, 2), Catch::Matchers::WithinAbs(-monInts[8], tol));
				REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
				REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
				REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
			}
		}
		SECTION("Translation and Rotation") {
			ptp::Transform::TranslateVertices(cube.vertices, translation);
			I += vol * (translation.dot(translation) * Eigen::Matrix3d::Identity() - translation * translation.transpose());
			ptp::Transform::RotateVertices(cube.vertices, Q);
			I = Q * I * Q.transpose();
			const Eigen::Vector3d CG = Q * translation;

			SECTION("Diameter") {
				REQUIRE_THAT(ptp::Polyhedron::Diameter(cube.vertices), Catch::Matchers::WithinAbs(diameter, tol));
			}
			SECTION("Monomial Integrals") {
				const auto monInts = ptp::Polyhedron::MonomialIntegrals(cube.vertices, cube.faces, 2);
				REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(vol, tol));
				REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(CG(0) * vol, tol));
				REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(CG(1) * vol, tol));
				REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(CG(2) * vol, tol));
				REQUIRE_THAT(I(0, 1), Catch::Matchers::WithinAbs(-monInts[5], tol));
				REQUIRE_THAT(I(0, 2), Catch::Matchers::WithinAbs(-monInts[6], tol));
				REQUIRE_THAT(I(1, 2), Catch::Matchers::WithinAbs(-monInts[8], tol));
				REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
				REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
				REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
			}
		}
	}
	SECTION("Brick with a hanging node") {
		Polyhedron brick = cuboid(1., 2., 3.);
		brick.vertices.push_back(.5 * (brick.vertices[5] + brick.vertices[6]));
		std::vector<size_t>& face = brick.faces[1];
		face = { 1, 2, 6, 8, 5 };
		for (size_t i = 0; i < face.size(); ++i) {
			REQUIRE_THAT(ptp::Polyhedron::MonomialIntegrals(brick.vertices, brick.faces, 0)[0], Catch::Matchers::WithinAbs(6., tol));
			std::rotate(face.begin(), face.begin() + 1, face.end());
		}
	}
	SECTION("Brick") {
		const double dx = 1., dy = 2., dz = 3.;
		Polyhedron cube = cuboid(dx, dy, dz);
		Eigen::Matrix3d I = cuboidInertiaTensor(dx, dy, dz);
		const Eigen::Vector3d translation(4., 5., 6.);
		const Eigen::Matrix3d Q = RodriguesTensor(Eigen::Vector3d(sqrt(2.) * .5, sqrt(2.) * .5, 0.), M_PI / 6);
		const double diameter = sqrt(_pow(dx, 2) + _pow(dy, 2) + _pow(dz, 2));
		const double vol = dx * dy * dz;
		SECTION("No Transformation") {
			SECTION("Diameter") {
				REQUIRE_THAT(ptp::Polyhedron::Diameter(cube.vertices), Catch::Matchers::WithinAbs(diameter, tol));
			}
			SECTION("Monomial Integrals") {
				const auto monInts = ptp::Polyhedron::MonomialIntegrals(cube.vertices, cube.faces, 2);
				REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(vol, tol));
				REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[5], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[6], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[8], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
				REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
				REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
			}
		}
		SECTION("Translation") {
			ptp::Transform::TranslateVertices(cube.vertices, translation);
			I += vol * (translation.dot(translation) * Eigen::Matrix3d::Identity() - translation * translation.transpose());
			SECTION("Diameter") {
				REQUIRE_THAT(ptp::Polyhedron::Diameter(cube.vertices), Catch::Matchers::WithinAbs(diameter, tol));
			}
			SECTION("Monomial Integrals") {
				const auto monInts = ptp::Polyhedron::MonomialIntegrals(cube.vertices, cube.faces, 2);
				REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(vol, tol));
				REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(translation(0) * vol, tol));
				REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(translation(1) * vol, tol));
				REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(translation(2) * vol, tol));
				REQUIRE_THAT(I(0, 1), Catch::Matchers::WithinAbs(-monInts[5], tol));
				REQUIRE_THAT(I(0, 2), Catch::Matchers::WithinAbs(-monInts[6], tol));
				REQUIRE_THAT(I(1, 2), Catch::Matchers::WithinAbs(-monInts[8], tol));
				REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
				REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
				REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
			}
		}
		SECTION("Rotation") {
			ptp::Transform::RotateVertices(cube.vertices, Q);
			I = Q * I * Q.transpose();

			SECTION("Diameter") {
				REQUIRE_THAT(ptp::Polyhedron::Diameter(cube.vertices), Catch::Matchers::WithinAbs(diameter, tol));
			}
			SECTION("Monomial Integrals") {
				const auto monInts = ptp::Polyhedron::MonomialIntegrals(cube.vertices, cube.faces, 2);
				REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(vol, tol));
				REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(I(0, 1), Catch::Matchers::WithinAbs(-monInts[5], tol));
				REQUIRE_THAT(I(0, 2), Catch::Matchers::WithinAbs(-monInts[6], tol));
				REQUIRE_THAT(I(1, 2), Catch::Matchers::WithinAbs(-monInts[8], tol));
				REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
				REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
				REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
			}
		}
		SECTION("Translation and Rotation") {
			ptp::Transform::TranslateVertices(cube.vertices, translation);
			I += vol * (translation.dot(translation) * Eigen::Matrix3d::Identity() - translation * translation.transpose());
			ptp::Transform::RotateVertices(cube.vertices, Q);
			I = Q * I * Q.transpose();
			const Eigen::Vector3d CG = Q * translation;

			SECTION("Diameter") {
				REQUIRE_THAT(ptp::Polyhedron::Diameter(cube.vertices), Catch::Matchers::WithinAbs(diameter, tol));
			}
			SECTION("Monomial Integrals") {
				const auto monInts = ptp::Polyhedron::MonomialIntegrals(cube.vertices, cube.faces, 2);
				REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(vol, tol));
				REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(CG(0) * vol, tol));
				REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(CG(1) * vol, tol));
				REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(CG(2) * vol, tol));
				REQUIRE_THAT(I(0, 1), Catch::Matchers::WithinAbs(-monInts[5], tol));
				REQUIRE_THAT(I(0, 2), Catch::Matchers::WithinAbs(-monInts[6], tol));
				REQUIRE_THAT(I(1, 2), Catch::Matchers::WithinAbs(-monInts[8], tol));
				REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
				REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
				REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
			}
		}
	}
	SECTION("Icosahedron") {
		Polyhedron ico = icosahedron();
		Eigen::Matrix3d I = icosahedronInertiaTensor();
		const Eigen::Vector3d translation(4., 5., 6.);
		const Eigen::Matrix3d Q = RodriguesTensor(Eigen::Vector3d(sqrt(2.) * .5, sqrt(2.) * .5, 0.), M_PI / 6);
		const double diameter = icosahedronDiameter();
		const double vol = icosahedronVolume();
		SECTION("No Transformation") {
			SECTION("Diameter") {
				REQUIRE_THAT(ptp::Polyhedron::Diameter(ico.vertices), Catch::Matchers::WithinAbs(diameter, tol));
			}
			SECTION("Monomial Integrals") {
				const auto monInts = ptp::Polyhedron::MonomialIntegrals(ico.vertices, ico.faces, 2);
				REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(vol, tol));
				REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[5], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[6], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[8], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
				REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
				REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
			}
		}
		SECTION("Translation") {
			ptp::Transform::TranslateVertices(ico.vertices, translation);
			I += vol * (translation.dot(translation) * Eigen::Matrix3d::Identity() - translation * translation.transpose());
			SECTION("Diameter") {
				REQUIRE_THAT(ptp::Polyhedron::Diameter(ico.vertices), Catch::Matchers::WithinAbs(diameter, tol));
			}
			SECTION("Monomial Integrals") {
				const auto monInts = ptp::Polyhedron::MonomialIntegrals(ico.vertices, ico.faces, 2);
				REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(vol, tol));
				REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(translation(0) * vol, tol));
				REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(translation(1) * vol, tol));
				REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(translation(2) * vol, tol));
				REQUIRE_THAT(I(0, 1), Catch::Matchers::WithinAbs(-monInts[5], tol));
				REQUIRE_THAT(I(0, 2), Catch::Matchers::WithinAbs(-monInts[6], tol));
				REQUIRE_THAT(I(1, 2), Catch::Matchers::WithinAbs(-monInts[8], tol));
				REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
				REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
				REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
			}
		}
		SECTION("Rotation") {
			ptp::Transform::RotateVertices(ico.vertices, Q);
			I = Q * I * Q.transpose();

			SECTION("Diameter") {
				REQUIRE_THAT(ptp::Polyhedron::Diameter(ico.vertices), Catch::Matchers::WithinAbs(diameter, tol));
			}
			SECTION("Monomial Integrals") {
				const auto monInts = ptp::Polyhedron::MonomialIntegrals(ico.vertices, ico.faces, 2);
				REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(vol, tol));
				REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(I(0, 1), Catch::Matchers::WithinAbs(-monInts[5], tol));
				REQUIRE_THAT(I(0, 2), Catch::Matchers::WithinAbs(-monInts[6], tol));
				REQUIRE_THAT(I(1, 2), Catch::Matchers::WithinAbs(-monInts[8], tol));
				REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
				REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
				REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
			}
		}
		SECTION("Translation and Rotation") {
			ptp::Transform::TranslateVertices(ico.vertices, translation);
			I += vol * (translation.dot(translation) * Eigen::Matrix3d::Identity() - translation * translation.transpose());
			ptp::Transform::RotateVertices(ico.vertices, Q);
			I = Q * I * Q.transpose();
			const Eigen::Vector3d CG = Q * translation;

			SECTION("Diameter") {
				REQUIRE_THAT(ptp::Polyhedron::Diameter(ico.vertices), Catch::Matchers::WithinAbs(diameter, tol));
			}
			SECTION("Monomial Integrals") {
				const auto monInts = ptp::Polyhedron::MonomialIntegrals(ico.vertices, ico.faces, 2);
				REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(vol, tol));
				REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(CG(0) * vol, tol));
				REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(CG(1) * vol, tol));
				REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(CG(2) * vol, tol));
				REQUIRE_THAT(I(0, 1), Catch::Matchers::WithinAbs(-monInts[5], tol));
				REQUIRE_THAT(I(0, 2), Catch::Matchers::WithinAbs(-monInts[6], tol));
				REQUIRE_THAT(I(1, 2), Catch::Matchers::WithinAbs(-monInts[8], tol));
				REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
				REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
				REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
			}
		}
	}

	SECTION("Dodecahedron") {
		Polyhedron dodeca = dodecahedron();
		Eigen::Matrix3d I = dodecahedronInertiaTensor();
		const Eigen::Vector3d translation(4., 5., 6.);
		const Eigen::Matrix3d Q = RodriguesTensor(Eigen::Vector3d(sqrt(2.) * .5, sqrt(2.) * .5, 0.), M_PI / 6);
		const double diameter = dodecahedronDiameter();
		const double vol = dodecahedronVolume();
		SECTION("No Transformation") {
			SECTION("Diameter") {
				REQUIRE_THAT(ptp::Polyhedron::Diameter(dodeca.vertices), Catch::Matchers::WithinAbs(diameter, tol));
			}
			SECTION("Monomial Integrals") {
				const auto monInts = ptp::Polyhedron::MonomialIntegrals(dodeca.vertices, dodeca.faces, 2);
				REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(vol, tol));
				REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[5], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[6], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[8], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
				REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
				REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
			}
		}
		SECTION("Translation") {
			ptp::Transform::TranslateVertices(dodeca.vertices, translation);
			I += vol * (translation.dot(translation) * Eigen::Matrix3d::Identity() - translation * translation.transpose());
			SECTION("Diameter") {
				REQUIRE_THAT(ptp::Polyhedron::Diameter(dodeca.vertices), Catch::Matchers::WithinAbs(diameter, tol));
			}
			SECTION("Monomial Integrals") {
				const auto monInts = ptp::Polyhedron::MonomialIntegrals(dodeca.vertices, dodeca.faces, 2);

				REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(vol, tol));
				REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(translation(0) * vol, tol));
				REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(translation(1) * vol, tol));
				REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(translation(2) * vol, tol));
				REQUIRE_THAT(I(0, 1), Catch::Matchers::WithinAbs(-monInts[5], tol));
				REQUIRE_THAT(I(0, 2), Catch::Matchers::WithinAbs(-monInts[6], tol));
				REQUIRE_THAT(I(1, 2), Catch::Matchers::WithinAbs(-monInts[8], tol));
				REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
				REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
				REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
			}
		}
		SECTION("Rotation") {
			ptp::Transform::RotateVertices(dodeca.vertices, Q);
			I = Q * I * Q.transpose();

			SECTION("Diameter") {
				REQUIRE_THAT(ptp::Polyhedron::Diameter(dodeca.vertices), Catch::Matchers::WithinAbs(diameter, tol));
			}
			SECTION("Monomial Integrals") {
				const auto monInts = ptp::Polyhedron::MonomialIntegrals(dodeca.vertices, dodeca.faces, 2);

				REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(vol, tol));
				REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(0.0, tol));
				REQUIRE_THAT(I(0, 1), Catch::Matchers::WithinAbs(-monInts[5], tol));
				REQUIRE_THAT(I(0, 2), Catch::Matchers::WithinAbs(-monInts[6], tol));
				REQUIRE_THAT(I(1, 2), Catch::Matchers::WithinAbs(-monInts[8], tol));
				REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
				REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
				REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
			}
		}
		SECTION("Translation and Rotation") {
			ptp::Transform::TranslateVertices(dodeca.vertices, translation);
			I += vol * (translation.dot(translation) * Eigen::Matrix3d::Identity() - translation * translation.transpose());
			ptp::Transform::RotateVertices(dodeca.vertices, Q);
			I = Q * I * Q.transpose();
			const Eigen::Vector3d CG = Q * translation;

			SECTION("Diameter") {
				REQUIRE_THAT(ptp::Polyhedron::Diameter(dodeca.vertices), Catch::Matchers::WithinAbs(diameter, tol));
			}
			SECTION("Monomial Integrals") {
				const auto monInts = ptp::Polyhedron::MonomialIntegrals(dodeca.vertices, dodeca.faces, 2);

				REQUIRE_THAT(monInts[0], Catch::Matchers::WithinAbs(vol, tol));
				REQUIRE_THAT(monInts[1], Catch::Matchers::WithinAbs(CG(0) * vol, tol));
				REQUIRE_THAT(monInts[2], Catch::Matchers::WithinAbs(CG(1) * vol, tol));
				REQUIRE_THAT(monInts[3], Catch::Matchers::WithinAbs(CG(2) * vol, tol));
				REQUIRE_THAT(I(0, 1), Catch::Matchers::WithinAbs(-monInts[5], tol));
				REQUIRE_THAT(I(0, 2), Catch::Matchers::WithinAbs(-monInts[6], tol));
				REQUIRE_THAT(I(1, 2), Catch::Matchers::WithinAbs(-monInts[8], tol));
				REQUIRE_THAT(I(0, 0), Catch::Matchers::WithinAbs(monInts[7] + monInts[9], tol));
				REQUIRE_THAT(I(1, 1), Catch::Matchers::WithinAbs(monInts[4] + monInts[9], tol));
				REQUIRE_THAT(I(2, 2), Catch::Matchers::WithinAbs(monInts[4] + monInts[7], tol));
			}
		}
	}
}

TEST_CASE("Unique planes with split faces") {
	for (int n = 1; n < 10; ++n) {
		// Unit cube with the top face split into n strips
		Polyhedron cube = cuboid(1., 1., 1.);
		cube.faces.pop_back();
		for (int i = 0; i <= n; ++i) {
			const double x = -.5 + i / (double)n;
			cube.vertices.emplace_back(x, -.5, .5);
			cube.vertices.emplace_back(x, .5, .5);
		}
		for (size_t i = 0; i < (size_t)n; ++i)
			cube.faces.push_back({ 8 + 2 * i, 10 + 2 * i, 11 + 2 * i, 9 + 2 * i });
		REQUIRE(ptp::Polyhedron::UniquePlanes(cube.vertices, cube.faces).size() == 6);
	}
}

TEST_CASE("Triangulation") {
	SECTION("Regular Polygons"){
		for (int nv = 3; nv < 10; ++nv){
			const auto polygon = regularPolygon(nv);
			const auto triangulation = ptp::Polygon2D::Triangulation(polygon);
			REQUIRE(triangulation.size() == nv - 2);
		}
	}
	SECTION("Aligned Sides"){
		std::vector<Eigen::Vector2d> polygon;
		polygon.emplace_back(1., 0.);
		polygon.emplace_back(0., 1.);
		polygon.emplace_back(0., 0.);
		for (int n = 0; n < 10; ++n){
			polygon.push_back((polygon[0] + polygon[2 + n]) / 2.);
			REQUIRE(ptp::Polygon2D::Triangulation(polygon).size() == 1);
		}
	}
	SECTION("Concave polygons, starting from every vertex") {
		const std::vector<Eigen::Vector2d> dart{ {4., 2.}, {0., 0.}, {4., -2.}, {1., 0.} };
		const std::vector<Eigen::Vector2d> u{ {0., 0.}, {3., 0.}, {3., 3.}, {2., 3.}, {2., 1.}, {1., 1.}, {1., 3.}, {0., 3.} };
		for (const double scale : { 1., 1e-3 }) {
			for (auto polygon : { dart, u }) {
				for (auto& vertex : polygon)
					vertex *= scale;
				const double area = ptp::Polygon2D::MonomialIntegrals(polygon, 0)[0];
				for (size_t i = 0; i < polygon.size(); ++i) {
					const auto triangulation = ptp::Polygon2D::Triangulation(polygon);
					REQUIRE(triangulation.size() == polygon.size() - 2);
					double sum = 0.;
					for (const auto& t : triangulation) {
						const double triangle = ptp::Polygon2D::MonomialIntegrals({ polygon[t[0]], polygon[t[1]], polygon[t[2]] }, 0)[0];
						REQUIRE(triangle > 0.);
						sum += triangle;
					}
					REQUIRE_THAT(sum / area, Catch::Matchers::WithinAbs(1., tol));
					std::rotate(polygon.begin(), polygon.begin() + 1, polygon.end());
				}
			}
		}
	}
	SECTION("Clockwise polygon") {
		const std::vector<Eigen::Vector2d> square{ {0., 0.}, {0., 1.}, {1., 1.}, {1., 0.} };
		REQUIRE_THROWS_AS(ptp::Polygon2D::Triangulation(square), std::invalid_argument);
	}
}

int main(int argc, char* argv[]) {
	int result = Catch::Session().run(argc, argv);
	return result;
}