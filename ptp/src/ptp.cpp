/**********************************************************************************************************************************
                                        Polytopes (PTP) Library by Tiago Fernandes Moherdaui

        This library provides polygon and polyhedra-related services aimed at implementations of the virtual element method.
		It relies on the monomial indexing proposed and implemented in the sibling library MNL (https://github.com/tiagomhrd/mnl)
            
**********************************************************************************************************************************/

#include "ptp.h"

#include <algorithm>
#include <numeric>
#include <stdexcept>

#include <Eigen/Eigen/Dense>
#include <mnl/include/mnl.hpp>
#include <mnl/include/glq.hpp>

namespace ptp {
    // Fills powers with {1, x, x^2, ...}
    static void FillPowers(std::vector<double>& powers, const double x)
    {
        powers[0] = 1.;
        for (size_t i = 1; i < powers.size(); ++i)
            powers[i] = powers[i - 1] * x;
    }

    /*
        Last step of the homogeneous numerical integration.
        Takes the boundary terms of each monomial and turns them into integrals over the domain, adding the terms that depend
        on the integrals of the derivatives. Those are of lower order, so they are always ready when needed.
        The loops follow the indexing in MNL: by total order k, then by decreasing exponent of x, then of y.
    */
    static void AddDerivativeTerms(std::vector<double>& integrals, const Eigen::Vector2d& x0, const int maxOrder)
    {
        int alpha = 0;
        for (int k = 0; k <= maxOrder; ++k) {
            const int lower = mnl::PSpace2D::SpaceDim(k - 2); // Index of the first monomial of order k - 1
            for (int ey = 0; ey <= k; ++ey, ++alpha) {
                const int ex = k - ey;
                if (ex > 0)
                    integrals[alpha] += x0(0) * ex * integrals[lower + ey];
                if (ey > 0)
                    integrals[alpha] += x0(1) * ey * integrals[lower + ey - 1];
                integrals[alpha] /= k + 2.;
            }
        }
    }
    // The domain can be a polygon (domainDimension = 2) or a polyhedron (domainDimension = 3).
    static void AddDerivativeTerms(std::vector<double>& integrals, const Eigen::Vector3d& x0, const int maxOrder, const int domainDimension)
    {
        int alpha = 0;
        for (int k = 0; k <= maxOrder; ++k) {
            const int lower = mnl::PSpace3D::SpaceDim(k - 2); // Index of the first monomial of order k - 1
            for (int eyz = 0; eyz <= k; ++eyz) {
                const int ex = k - eyz;
                const int dx = lower + mnl::PSpace2D::SpaceDim(eyz - 1), dyz = lower + mnl::PSpace2D::SpaceDim(eyz - 2);
                for (int ez = 0; ez <= eyz; ++ez, ++alpha) {
                    const int ey = eyz - ez;
                    if (ex > 0)
                        integrals[alpha] += x0(0) * ex * integrals[dx + ez];
                    if (ey > 0)
                        integrals[alpha] += x0(1) * ey * integrals[dyz + ez];
                    if (ez > 0)
                        integrals[alpha] += x0(2) * ez * integrals[dyz + ez - 1];
                    integrals[alpha] /= k + (double)domainDimension;
                }
            }
        }
    }

    const std::vector<double> Polygon2D::MonomialIntegrals(const std::vector<Eigen::Vector2d>& vertices, const int maxOrder)
    {
        std::vector<double> integrals(mnl::PSpace2D::SpaceDim(maxOrder));
        if (integrals.empty())
            return integrals;

        const Eigen::Vector2d& x0 = vertices[0];
        // This rule is exact for every order up to maxOrder
        const auto quadrature = mnl::GaussLegendreR(maxOrder);
        std::vector<double> xPowers(maxOrder + 1), yPowers(maxOrder + 1);

        // The edges connected to x0 do not contribute
        for (size_t e = 1; e + 1 < vertices.size(); ++e) {
            const Eigen::Vector2d fromX0 = vertices[e] - x0, edge = vertices[e + 1] - vertices[e];
            const double edgeConstant = fromX0(0) * edge(1) - fromX0(1) * edge(0);
            for (const auto& [xig, wg] : quadrature) {
                const Eigen::Vector2d pos = vertices[e] * (1 - xig) + vertices[e + 1] * xig;
                FillPowers(xPowers, pos(0));
                FillPowers(yPowers, pos(1));
                const double weight = wg * edgeConstant;
                size_t alpha = 0;
                for (int k = 0; k <= maxOrder; ++k)
                    for (int ey = 0; ey <= k; ++ey)
                        integrals[alpha++] += weight * xPowers[k - ey] * yPowers[ey];
            }
        }

        AddDerivativeTerms(integrals, x0, maxOrder);
        return integrals;
    }

    const double Polygon2D::Diameter(const std::vector<Eigen::Vector2d>& vertices)
    {
        size_t nv = vertices.size();
        double diameter = 0.0;
        for (size_t i = 0; i < nv - 1; ++i)
            for (size_t j = i + 1; j < nv; ++j)
                diameter = std::max(diameter, (vertices[i] - vertices[j]).norm());
        return diameter;
    }

    static Eigen::Vector3d LineEquation(const Eigen::Vector2d& tau, const Eigen::Vector2d& point) {
        return Eigen::Vector3d(tau(1) * point(0) - tau(0) * point(1), -tau(1), tau(0)).normalized();
    };
    static void RemoveColinear(std::vector<Eigen::Vector3d>& lines) {
        if (lines.size() < 4)
            return;

        // Second step - remove repeated
        for (size_t i = 0; i < lines.size(); ++i) {
            const auto current = lines[i];
            lines.erase(std::remove_if(lines.begin() + i + 1, lines.end(),
                [&current](const auto& other) { return current.dot(other) >= 1. - 1e-9; }), lines.end());
        }
    };
    const std::vector<Eigen::Vector3d> Polygon2D::UniqueSides(const std::vector<Eigen::Vector2d>& vertices)
    {
        std::vector<Eigen::Vector3d> out;
        const size_t nv = vertices.size();
        out.reserve(nv);

        for (size_t v = 0; v < nv; ++v) {
            out.push_back(LineEquation((vertices[(v + 1) % nv] - vertices[v]), vertices[v]));
        }

        if (nv == 3)
            return out;

        RemoveColinear(out);
        return out;
    }

    const std::vector<Eigen::Vector3d> Polygon2D::UniqueReentrantSides(const std::vector<Eigen::Vector2d>& vertices)
    {
        std::vector<Eigen::Vector3d> out;

        const size_t nv = vertices.size();
        out.reserve(nv);

        // First step - sliding window of 3 vertices
        for (size_t v = nv; v < 2 * nv; ++v) {
            const auto prev = vertices[(v - 1) % nv],
                curr = vertices[v % nv],
                next = vertices[(v + 1) % nv];
            const auto ni = Eigen::Vector2d(curr(1) - prev(1), prev(0) - curr(0));
            const Eigen::Vector2d taui1 = next - curr;
            if (ni.dot(taui1) > .0) {
                out.push_back(LineEquation(curr - prev, curr));
                out.push_back(LineEquation(taui1, curr));
            }
        }

        // Second step - remove repeated
        RemoveColinear(out);

        return out;
    }

    static int Orientation(const Eigen::Vector2d& p0, const Eigen::Vector2d& p1, const Eigen::Vector2d& p2){
        //This was adapted from https://www.geeksforgeeks.org/check-if-two-given-line-segments-intersect/
        // Tolerance for detecting colinearity
        constexpr double tol = 1e-6;

        const Eigen::Vector2d p1p0 = p1 - p0 , p2p1 = p2 - p1;
        double aux = p1p0[1] * p2p1[0] - p1p0[0] * p2p1[1];

        if (aux > tol) 
            return 1;
        if (aux < -tol) 
            return 2;
        return 0;
    }

    static bool LinesIntersect(const std::array<Eigen::Vector2d, 2>& one, const std::array<Eigen::Vector2d, 2>& other) {
        // This algorithm was adapted from https://www.geeksforgeeks.org/check-if-two-given-line-segments-intersect/
        // This is performed with orientation checks
        int o1 = Orientation(one[0], one[1], other[0]);
        int o2 = Orientation(one[0], one[1], other[1]);
        int o3 = Orientation(other[0], other[1], one[0]);
        int o4 = Orientation(other[0], other[1], one[1]);

        // Specific check for Diagonals
        // If any point is collinear, this means the diagonal connects to an extremity, therefore there is no intersection.
        if (o1 * o2 * o3 * o4 == 0)
            return false;

        if (o1 != o2 && o3 != o4)
            return true;

        return false;
    }

    static bool IsDiagonal(const std::vector<Eigen::Vector2d>& polygon, const std::array<Eigen::Vector2d, 2>& line){
        const size_t nv = polygon.size();
        std::vector<std::array<Eigen::Vector2d, 2>> edges;
        edges.reserve(nv);
        for (size_t i{}; i < nv - 1; ++i)
            edges.emplace_back(std::array<Eigen::Vector2d, 2>{polygon[i], polygon[i + 1]});
        
        auto IntersectsWithLine = [&line](const auto& edge){ return LinesIntersect(line, edge); };
        return std::none_of(edges.cbegin(), edges.cend(), IntersectsWithLine);
    }

    // Checks if any other vertex of the polygon lies in the closed triangle formed by an ear, given by its tip.
    static bool EarContainsVertex(const std::vector<Eigen::Vector2d>& polygon, const size_t tip) {
        const size_t nv = polygon.size();
        const Eigen::Vector2d& a = polygon[(tip + nv - 1) % nv], b = polygon[tip], c = polygon[(tip + 1) % nv];
        // Twice the signed area of a triangle
        auto Cross = [](const Eigen::Vector2d& p, const Eigen::Vector2d& q, const Eigen::Vector2d& r) {
            return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]);
        };
        // Relative to the size of the ear
        const double tol = 1e-12 * std::max({ (b - a).squaredNorm(), (c - b).squaredNorm(), (a - c).squaredNorm() });

        for (size_t i = 2; i < nv - 1; ++i) {
            const size_t v = (tip + i) % nv;
            const Eigen::Vector2d& p = polygon[v];
            const double diagonalSide = Cross(c, a, p);
            if (Cross(a, b, p) < -tol || Cross(b, c, p) < -tol || diagonalSide < -tol)
                continue;
            // Hanging nodes along the diagonal do not invalidate the ear.
            if (diagonalSide <= tol && std::abs(Cross(polygon[(v + nv - 1) % nv], p, polygon[(v + 1) % nv])) <= tol)
                continue;
            return true;
        }
        return false;
    }

    /* This is an implementation of the Ear Clipping algorithm for polygon triangulation */
    const std::vector<std::array<size_t, 3>> Polygon2D::Triangulation(const std::vector<Eigen::Vector2d> &vertices)
    {
        std::vector<std::array<size_t, 3>> out;
        out.reserve(vertices.size() - size_t{2});

        // Setup tolerances
        constexpr double areaTolerance = 1e-3; // Maybe take this as an optional parameter
        const double thisArea = MonomialIntegrals(vertices, 0)[0];
        const double tolerableArea = thisArea * areaTolerance;
        
        // Vector tracking indices of remaining vertices
        std::vector<size_t> indices(vertices.size());
        std::iota(std::begin(indices), std::end(indices), 0);

        // Auxiliar Lambdas
        auto GetPointLambda = [&vertices](const size_t i) { return vertices[i]; };
        auto GetTrialEarLambda = [&GetPointLambda](const std::array<size_t, 3>& indices) {
            std::vector<Eigen::Vector2d> trialEar;
            trialEar.reserve(3);
            std::transform(indices.cbegin(), indices.cend(), std::back_inserter(trialEar), GetPointLambda);
            return trialEar;
        };

        size_t start = 0;
        size_t rejected = 0; // Consecutive candidates rejected since the last vertex was removed
        while (indices.size() > 3) {
            if (rejected == indices.size())
                throw std::invalid_argument("ptp::Polygon2D::Triangulation: no valid ear found, vertices must form a simple polygon ordered counterclockwise.");

            // Get remaining polygon
            const auto nv = indices.size();
            std::vector<Eigen::Vector2d> vanGogh;
            vanGogh.reserve(indices.size());
            std::transform(indices.cbegin(), indices.cend(), std::back_inserter(vanGogh), GetPointLambda);

            // Get trial ear
            const std::array<size_t, 3> earIndices{ indices[start], indices[(start + 1) % nv], indices[(start + 2) % nv] };
            const std::vector<Eigen::Vector2d> trialEar = GetTrialEarLambda(earIndices);
            const std::array<Eigen::Vector2d, 2> trialDiagonal{trialEar[0], trialEar[2]};
            
            // Check criteria
            const double earArea = MonomialIntegrals(trialEar, 0)[0];
            
            // Colinear edges
            if (abs(earArea) < tolerableArea){
                // Remove middle node and try again
                const auto& earTipIterator = std::find(indices.cbegin(), indices.cend(), earIndices[1]);
                indices.erase(earTipIterator);
                start %= (nv - 1);
                rejected = 0;
                continue;
            }

            // Not a valid diagonal.
            if (earArea < 0.0) {
                start = (start + 1) % nv;
                ++rejected;
                continue;
            }

            // Reaching here implies earArea > tolerableArea
            // Check if trialDiagonal intersects any of the edges, or if it lies outside of the polygon
            if (IsDiagonal(vanGogh, trialDiagonal) && !EarContainsVertex(vanGogh, (start + 1) % nv)) {
                out.emplace_back(std::move(earIndices));
                const auto& earTipIterator = std::find(indices.cbegin(), indices.cend(), earIndices[1]);
                indices.erase(earTipIterator);
                start %= (nv - 1);
                rejected = 0;
                continue;
            }

            // If the ear is not valid, try the next one.
            start = (start + 1) % nv;
            ++rejected;
        }

        // Reaching here means only one triangle is left in indices.
        const std::array<size_t, 3> lastEarIndices{ indices[0], indices[1], indices[2] };
        const double lastEarArea = MonomialIntegrals(GetTrialEarLambda(lastEarIndices), 0)[0];
        if (lastEarArea > tolerableArea)
            out.emplace_back(lastEarIndices);
        
        return out;
    }

    const std::vector<double> Polygon3D::MonomialIntegrals(const std::vector<Eigen::Vector3d>& vertices, int maxOrder)
    {
        std::vector<double> integrals(mnl::PSpace3D::SpaceDim(maxOrder));
        if (integrals.empty())
            return integrals;

        const Eigen::Vector3d& x0 = vertices[0];
        const Eigen::Vector3d faceNormal = Normal(vertices);
        // This rule is exact for every order up to maxOrder
        const auto quadrature = mnl::GaussLegendreR(maxOrder);
        std::vector<double> xPowers(maxOrder + 1), yPowers(maxOrder + 1), zPowers(maxOrder + 1);

        // The edges connected to x0 do not contribute
        for (size_t e = 1; e + 1 < vertices.size(); ++e) {
            const Eigen::Vector3d fromX0 = vertices[e] - x0, edge = vertices[e + 1] - vertices[e];
            const double edgeConstant = fromX0.cross(edge).dot(faceNormal);
            for (const auto& [xig, wg] : quadrature) {
                const Eigen::Vector3d pos = vertices[e] * (1 - xig) + vertices[e + 1] * xig;
                FillPowers(xPowers, pos(0));
                FillPowers(yPowers, pos(1));
                FillPowers(zPowers, pos(2));
                const double weight = wg * edgeConstant;
                size_t alpha = 0;
                for (int k = 0; k <= maxOrder; ++k)
                    for (int eyz = 0; eyz <= k; ++eyz) {
                        const double weightedX = weight * xPowers[k - eyz];
                        for (int ez = 0; ez <= eyz; ++ez)
                            integrals[alpha++] += weightedX * yPowers[eyz - ez] * zPowers[ez];
                    }
            }
        }

        AddDerivativeTerms(integrals, x0, maxOrder, 2);
        return integrals;
    }

    const double Polygon3D::Diameter(const std::vector<Eigen::Vector3d>& vertices)
    {
        size_t nv = vertices.size();
        double diameter = 0.0;
        for (size_t i = 0; i < nv - 1; ++i)
            for (size_t j = i + 1; j < nv; ++j)
                diameter = std::max(diameter, (vertices[i] - vertices[j]).norm());
        return diameter;
    }

    const Eigen::Vector3d Polygon3D::Normal(const std::vector<Eigen::Vector3d>& vertices)
    {
        // Newell's method: summing over every edge handles collinear and reentrant vertices.
        const Eigen::Vector3d& x0 = vertices[0];
        Eigen::Vector3d areaVector = Eigen::Vector3d::Zero();
        for (size_t v = 1; v + 1 < vertices.size(); ++v)
            areaVector += (vertices[v] - x0).cross(vertices[v + 1] - x0);
        return areaVector.normalized();
    }

    const Eigen::Vector4d Polygon3D::PlaneEquation(const std::vector<Eigen::Vector3d>& vertices)
    {
        const Eigen::Vector3d normal = -Normal(vertices); // Minus sign to ensure this function takes positive values inside the polyhedron
        return Eigen::Vector4d(-normal.dot(vertices[0]), normal(0), normal(1), normal(2)).normalized();
    }

    const std::vector<Eigen::Vector3d> Polygon3D::GetVertices(const std::vector<Eigen::Vector3d>& polyhedronVertices, const std::vector<size_t>& faceIndices)
    {
        std::vector<Eigen::Vector3d> vertices;
        vertices.reserve(faceIndices.size());
        std::for_each(faceIndices.cbegin(), faceIndices.cend(), [&vertices, &polyhedronVertices](const size_t index) { vertices.emplace_back(polyhedronVertices[index]); });
        return vertices;
    }

    const std::vector<double> Polyhedron::MonomialIntegrals(const std::vector<Eigen::Vector3d>& vertices, const std::vector<std::vector<size_t>>& faces, int maxOrder)
    {
        std::vector<double> integrals(mnl::PSpace3D::SpaceDim(maxOrder));
        const Eigen::Vector3d& x0 = vertices[0];

        for (const auto& face : faces) {
            // The faces connected to x0 do not contribute
            if (std::find(face.cbegin(), face.cend(), 0) != face.cend())
                continue;
            const std::vector<Eigen::Vector3d> faceVertices = Polygon3D::GetVertices(vertices, face);
            const double faceConstant = (faceVertices[0] - x0).dot(Polygon3D::Normal(faceVertices));
            const std::vector<double> faceIntegrals = Polygon3D::MonomialIntegrals(faceVertices, maxOrder);
            for (size_t alpha = 0; alpha < integrals.size(); ++alpha)
                integrals[alpha] += faceConstant * faceIntegrals[alpha];
        }

        AddDerivativeTerms(integrals, x0, maxOrder, 3);
        return integrals;
    }

    const double Polyhedron::Diameter(const std::vector<Eigen::Vector3d>& vertices)
    {
        size_t nv = vertices.size();
        double diameter = 0.0;
        for (size_t i = 0; i < nv - 1; ++i)
            for (size_t j = i + 1; j < nv; ++j)
                diameter = std::max(diameter, (vertices[i] - vertices[j]).norm());
        return diameter;
    }

    static void RemoveCoplanar(std::vector<Eigen::Vector4d>& planes) {
        if (planes.size() < 5)
            return;

        // Second step - remove repeated
        for (size_t i = 0; i < planes.size(); ++i) {
            const auto current = planes[i];
            planes.erase(std::remove_if(planes.begin() + i + 1, planes.end(),
                [&current](const auto& other) { return current.dot(other) >= 1. - 1e-9; }), planes.end());
        }
    }
    const std::vector<Eigen::Vector4d> Polyhedron::UniquePlanes(const std::vector<Eigen::Vector3d>& vertices, const std::vector<std::vector<size_t>>& faces)
    {
        std::vector<Eigen::Vector4d> out;
        out.reserve(faces.size());
        for (const auto& face : faces)
            out.push_back(Polygon3D::PlaneEquation(Polygon3D::GetVertices(vertices, face)));

        RemoveCoplanar(out);

        return out;
    }

    void Transform::TranslateVertices(std::vector<Eigen::Vector3d>& vertices, const Eigen::Vector3d& translation)
    {
        std::transform(vertices.cbegin(), vertices.cend(), vertices.begin(), [&translation](const auto& pos) { return pos + translation; });
    }
    void Transform::RotateVertices(std::vector<Eigen::Vector3d>& vertices, const Eigen::Matrix3d& Q)
    {
        std::transform(vertices.cbegin(), vertices.cend(), vertices.begin(), [&Q](const auto& pos) { return Q * pos; });
    }
}