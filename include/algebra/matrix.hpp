/***************************************************************************
 *            algebra/matrix.hpp
 *
 *  Copyright  2013-20  Pieter Collins
 *  Copyright  2026  Luca Geretti
 *
 ****************************************************************************/

/*
 *  This file is part of Ariadne Algebra.
 *
 *  Ariadne Algebra is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  Ariadne Algebra is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Algebra.  If not, see <https://www.gnu.org/licenses/>.
 */

/** @file algebra/matrix.hpp
 *  @brief Matrix storage, arithmetic, and linear algebra algorithms.
 */

#ifndef ARIADNE_MATRIX_HPP
#define ARIADNE_MATRIX_HPP

#include <initializer_list>

#include "covector.hpp"
#include "numeric/numeric.hpp"
#include "vector.hpp"

namespace Ariadne {

template<class T>
using InitializerList = InitializerList<T>;

/************ Matrix *********************************************************/

template<class X>
class Vector;
template<class X>
class Covector;

template<class X>
class Matrix;
template<class M>
struct MatrixRow;
template<class M>
struct MatrixRows;
template<class M>
struct MatrixColumn;
template<class M>
struct MatrixTranspose;
template<class M1, class M2>
struct MatrixMatrixProduct;
template<class M1, class V2>
struct MatrixVectorProduct;

template<class M>
using Row = MatrixRow<M>;
template<class M>
using Column = MatrixColumn<M>;
template<class M>
using Transpose = MatrixTranspose<M>;

class PivotMatrix;
template<class X>
struct PLUMatrix;
template<class X>
struct QRMatrix;

/** @brief Exception reporting singular matrix. */
class SingularMatrixException : public std::runtime_error {
  public:
    using std::runtime_error::runtime_error;
};

template<class X>
using UniformMatrixNormType = decltype(abs(declval<X>()) + abs(declval<X>()));

/** @brief Declare matrix operations for the supported operand types. */
class DeclareMatrixOperations {
    /** @brief Return the product. */
    template<class X1, class X2>
    friend Matrix<ProductType<Scalar<X1>, X2>> operator*(X1 const& s, const Matrix<X2>& A);
    /** @brief Return the product. */
    template<class X1, class X2>
    friend Matrix<ProductType<X1, Scalar<X2>>> operator*(const Matrix<X1>& A, X2 const& s);
    /** @brief Return the quotient. */
    template<class X1, class X2>
    friend Matrix<QuotientType<X1, Scalar<X2>>> operator/(const Matrix<X1>& A, X2 const& s);
    /** @brief Multiply by the operand in place. */
    template<class X1, class X2>
    friend Matrix<InplaceProductType<X1, X2>>& operator*=(Matrix<X1>& A, X2 const& s);
    /** @brief Divide by the operand in place. */
    template<class X1, class X2>
    friend Matrix<InplaceQuotientType<X1, X2>>& operator/=(Matrix<X1>& A, X2 const& s);

    /** @brief Return the sum or unary positive value. */
    template<class X>
    friend Matrix<X> operator+(Matrix<X> A);
    /** @brief Return the difference or additive inverse. */
    template<class X>
    friend Matrix<X> operator-(Matrix<X> A);
    /** @brief Return the sum or unary positive value. */
    template<class X1, class X2>
    friend Matrix<SumType<X1, X2>> operator+(const Matrix<X1>& A1, const Matrix<X2>& A2);
    /** @brief Return the difference or additive inverse. */
    template<class X1, class X2>
    friend Matrix<DifferenceType<X1, X2>> operator-(const Matrix<X1>& A1, const Matrix<X2>& A2);
    /** @brief Return the product. */
    template<class X1, class X2>
    friend Matrix<ArithmeticType<X1, X2>> operator*(const Matrix<X1>& A1, const Matrix<X2>& A2);
    /** @brief Return the product. */
    template<class X1, class X2>
    friend Vector<ArithmeticType<X1, X2>> operator*(const Matrix<X1>& A1, const Vector<X2>& v2);
    /** @brief Return the product. */
    template<class X1, class X2>
    friend Covector<ArithmeticType<X1, X2>> operator*(const Covector<X1>& u1, const Matrix<X2>& A2);
    /** @brief Return the product. */
    template<class X1, class X2>
    friend Matrix<ProductType<X1, X2>> operator*(const Vector<X1>& v1, const Covector<X2>& u2);

    /** @brief Return the product. */
    template<class X1, class X2>
    friend Matrix<ArithmeticType<X1, X2>> operator*(const Matrix<X1>& A1, const Transpose<Matrix<X2>>& A2);
    /** @brief Return the product. */
    template<class X1, class X2>
    friend Matrix<ArithmeticType<X1, X2>> operator*(const Transpose<Matrix<X1>>& A1, const Matrix<X2>& A2);
    /** @brief Return the product. */
    template<class X1, class X2>
    friend Vector<ArithmeticType<X1, X2>> operator*(const Transpose<Matrix<X1>>& A1, const Vector<X2>& v2);

    /** @brief Return the norm. */
    template<class X>
    friend UniformMatrixNormType<X> norm(const Matrix<X>& A);

    /** @brief Test equality of the operands. */
    template<class X1, class X2>
    friend decltype(declval<X1>() == declval<X2>()) operator==(const Matrix<X1>& A1, const Matrix<X2>& A2);
};

template<class M>
struct MatrixExpression : DeclareMatrixOperations {
    /** @brief Apply the callable to the supplied arguments. */
    const M& operator()() const { return static_cast<const M&>(*this); }
};
/** @brief Container interface for matrix elements. */
template<class M>
struct MatrixContainer : public MatrixExpression<M> {};

/*

template<class X1, class X2=Void> struct MatrixOperations;

class DispatchMatrixOperations {
    template<class X1, class X2> friend Matrix<ProductType<Scalar<X1>,X2>> operator*(X1 const& s, Matrix<X2> const& A) { return MatrixOperations<X1,X2>::_mul(s,A); }
    template<class X1, class X2> friend Matrix<ProductType<X1,Scalar<X2>>> operator*(Matrix<X1> const& A, X2 const& s) { return MatrixOperations<X1,X2>::_mul(A,s); }
    template<class X1, class X2> friend Matrix<QuotientType<X1,Scalar<X2>>> operator/(Matrix<X1> const& A, X2 const& s) { return MatrixOperations<X1,X2>::_div(A,s); }

    template<class X> friend Matrix<X> operator+(Matrix<X> A) { return MatrixOperations<X>::_pos(A); }
    template<class X> friend Matrix<X> operator-(Matrix<X> A) { return MatrixOperations<X>::_neg(A); }
    template<class X1, class X2> friend Matrix<SumType<X1,X2>> operator+(Matrix<X1> const& A1, Matrix<X2> const& A2) { return MatrixOperations<X1,X2>::_add(A1,A2); }
    template<class X1, class X2> friend Matrix<DifferenceType<X1,X2>> operator-(Matrix<X1> const& A1, Matrix<X2> const& A2) { return MatrixOperations<X1,X2>::_sub(A1,A2); }
    template<class X1, class X2> friend Matrix<ArithmeticType<X1,X2>> operator*(Matrix<X1> const& A1, Matrix<X2> const& A2) { return MatrixOperations<X1,X2>::_mul(A1,A2); }
    template<class X1, class X2> friend Vector<ArithmeticType<X1,X2>> operator*(Matrix<X1> const& A1, Vector<X2> const& v2) { return MatrixOperations<X1,X2>::_mul(A1,v2); }
    template<class X1, class X2> friend Covector<ArithmeticType<X1,X2>> operator*(Covector<X1> const& u1, Matrix<X2> const& A2) { return MatrixOperations<X1,X2>::_mul(u1,A2); }
    template<class X1, class X2> friend Matrix<ProductType<X1,X2>> operator*(Vector<X1> const& v1, Covector<X2> const& u2) { return MatrixOperations<X1,X2>::_mul(v1,u2); }

    template<class X1, class X2> friend decltype(declval<X1>()==declval<X2>()) operator==(Matrix<X1> const& A1, Matrix<X2> const& A2);
};
*/

//! \ingroup LinearAlgebraSubModule
//! \brief Matrices over some type \a X.
template<class X>
class Matrix
    : public MatrixContainer<Matrix<X>> {
    SizeType _rs;
    SizeType _cs;
    UniformArray<X> _ary;

  public:
    typedef X ScalarType;
    typedef X ValueType;

  public:
    //!@{
    //! \name Constructors

    //! Destructor
    ~Matrix();

    //! Construct a matrix with \a r rows and \a c columns with values initialised to \a x.
    Matrix(SizeType m, SizeType n, Ariadne::CharacteristicsType<X> prs);

    //! Construct a matrix with \a r rows and \a c columns with values initialised to \a x.
    Matrix(SizeType m, SizeType n, const X& z);

    //! Construct a matrix from parameters of \a X.
    template<class... PRS>
        requires Constructible<X, Nat, PRS...>
    explicit Matrix(SizeType m, SizeType n, PRS... prs)
        : Matrix(m, n, X(prs...)) {}

    //! Construct a matrix with \a r rows and \a c columns, with values initialised from the C-style array beginning at \a ptr in row-major format. The value in the \a i<sup>th</sup> row and \a j<sup>th</sup> column of the resulting matrix is \a ptr[i*c+j].
    Matrix(SizeType m, SizeType n, const X* p);

    //! Construct a matrix using initializer lists.
    Matrix(InitializerList<InitializerList<X>> lst);

    //! Construct a matrix using initializer lists.
    template<class... PRS>
        requires Constructible<X, ExactDouble, PRS...>
    explicit Matrix(InitializerList<InitializerList<ExactDouble>> lst, PRS... prs);
    /** @brief Construct a \c Matrix from lst, prs. */
    template<class... PRS>
        requires Constructible<X, Dbl, PRS...>
    explicit Matrix(InitializerList<InitializerList<Dbl>> lst, PRS... prs);

    //! \brief Generate from a function (object) \a g of type \a G mapping an index pair to a value. */
    template<class G>
        requires InvocableReturning<X, G, SizeType, SizeType>
    Matrix(SizeType m, SizeType n, const G& g);

    //!@{
    //! \name Static constructors

    //! \brief The zero matrix with \a m rows and \a n columns.
    static Matrix<X> zero(SizeType m, SizeType n, CharacteristicsType<X> z);
    //! \brief The identity matrix with \a n rows and \a n columns.
    static Matrix<X> identity(SizeType n, CharacteristicsType<X> z);

    //! \brief The zero matrix with \a m rows and \a n columns, with elements described by the characteristics \a prs.
    template<class... PRS>
        requires Constructible<X, Nat, PRS...>
    static Matrix<X> zero(SizeType m, SizeType n, PRS... prs);
    //! \brief The itentity matrix with \a n rows and \a n columns, with elements described by the characteristics \a prs.
    template<class... PRS>
        requires Constructible<X, Nat, PRS...>
    static Matrix<X> identity(SizeType n, PRS... prs);
    //!@}

    /** @brief Construct a \c Matrix from A. */
    template<AMatrixExpressionOver<X> M>
    Matrix(const M& A);
    /** @brief Assign the supplied value and return this object. */
    template<AMatrixExpressionOver<X> M>
    Matrix<X>& operator=(const M& A);
    /** @brief Construct a \c Matrix from A. */
    template<AMatrixExpression M>
        requires ExplicitlyConvertible<typename M::ScalarType, X>
    explicit Matrix(const M& A);

    /** @brief Construct a \c Matrix from A, prs. */
    template<AMatrixExpression M, class... PRS>
        requires Constructible<X, typename M::ScalarType, PRS...>
    explicit Matrix(const M& A, PRS... prs);

    /** @brief Add the operand in place. */
    template<class M>
    Matrix<X>& operator+=(const M& A);
    /** @brief Subtract the operand in place. */
    template<class M>
    Matrix<X>& operator-=(const M& A);

    //! \brief The number of rows of the matrix.
    SizeType row_size() const;
    //! \brief The number of columns of the matrix.
    SizeType column_size() const;
    //! \brief Resize to an \a m by \a n matrix.
    Void resize(SizeType m, SizeType n);
    //! \brief Get the value stored in the \a i<sup>th</sup> row and \a j<sup>th</sup> column.
    ElementReference<X>& at(SizeType i, SizeType j);
    /** @brief Return the element at the specified index. */
    const X& at(SizeType i, SizeType j) const;
    //! \brief Get the value stored in the \a i<sup>th</sup> row and \a j<sup>th</sup> column.
    const X& get(SizeType i, SizeType j) const;
    //! \brief %Set the value stored in the \a i<sup>th</sup> row and \a j<sup>th</sup> column to \a x.
    Void set(SizeType i, SizeType j, const X& x);
    /** @brief Replace the selected value. */
    template<AssignableTo<X> Y>
    Void set(SizeType i, SizeType j, const Y& y);
    //! \brief A pointer to the first element of the data storage.
    const X* begin() const;

#ifdef DOXYGEN
    //! \brief C-style subscripting operator.
    X& operator[][](SizeType i, SizeType j);
    //! \brief C-style constant subscripting operator.
    const X& operator[][](SizeType i, SizeType j) const;
    //! \brief C-style range subscripting operator.
    MatrixRange<Matrix<X>>& operator[][](Range is, Range js);
    //! \brief C-style constant subscripting operator.
    const MatrixRange<Matrix<X>>& operator[][](Range i, Range js) const;
#else
    /** @brief Return the selected element or component. */
    MatrixRow<const Matrix<X>> operator[](SizeType i) const;
    /** @brief Return the selected element or component. */
    MatrixRow<Matrix<X>> operator[](SizeType i);
    /** @brief Return the selected element or component. */
    MatrixRows<const Matrix<X>> operator[](Range is) const;
    /** @brief Return the selected element or component. */
    MatrixRows<Matrix<X>> operator[](Range is);
#endif
    //! \brief The characteristic properties needed to create a zero element of the field/algebra of the matrix.
    Ariadne::CharacteristicsType<X> element_characteristics() const;
    //! \brief The zero element of the field/algebra of the matrix.
    X zero_element() const;

  private:
    /** @brief Check that the element access is within the allocated data. */
    Void _check_data_access(SizeType i, SizeType j) const;
    /** @brief Write the value to the output stream. */
    OutputStream& _write(OutputStream& os) const;

    /** @brief Write the value to the output stream. */
    template<class T>
    friend OutputStream& operator<<(OutputStream& os, const Matrix<T>& A);
};

template<class X>
struct IsMatrix<Matrix<X>> : True {};
/** @brief Compile-time predicate testing whether a type is matrix expression. */
template<class X>
struct IsMatrixExpression<Matrix<X>> : True {};

template<AMatrixExpression M1, AMatrixExpression M2>
auto operator==(M1 const& A1, M2 const& A2) -> decltype(declval<ScalarType<M1>>() == declval<ScalarType<M2>>());

template<class X>
OutputStream& operator<<(OutputStream& os, const Matrix<X>& A);
template<AMatrixExpression M>
OutputStream& operator<<(OutputStream& os, const M& A);

/************ Combinatorial Matrices *********************************************************/

//! \ingroup LinearAlgebraSubModule
//! \brief Permutation matrices defined as a sequence of transpositions.
//! \details Pre-multiplying a matrix \f$A\f$ by the pivot matrix with pivots \f$[p_0,p_1,\ldots,p_{n-1}]\f$
//!   first swaps row \f$0\f$ of \f$A\f$ with row \f$p_0\f$, then row \f$1\f$ of the new matrix with row \f$p_1\geq1\f$ of the new matrix,
//!   continuing until the final row. This allows all row permutations to be realised.
class PivotMatrix {
    Array<SizeType> _ary;

  public:
    /** @brief Construct a \c PivotMatrix from n. */
    PivotMatrix(SizeType n = 0u) : _ary(n) {
        for (SizeType i = 0; i != n; ++i) {
            _ary[i] = i;
        }
    }
    /** @brief Construct the identity. */
    static PivotMatrix identity(SizeType n) { return PivotMatrix(n); }
    /** @brief Return the number of elements. */
    SizeType size() const { return _ary.size(); }
    /** @brief Select or apply the matrix pivot. */
    const SizeType& pivot(SizeType i) const { return _ary[i]; }
    /** @brief Select or apply the matrix pivot. */
    SizeType& pivot(SizeType i) { return _ary[i]; }
    /** @brief Convert to matrix< x >. */
    template<class X>
    operator Matrix<X>() const;
};
/** @brief Write the value to the output stream. */
OutputStream& operator<<(OutputStream& os, const PivotMatrix& pv);
/** @brief Return the product. */
template<class X>
Vector<X> operator*(PivotMatrix, Vector<X>);
template<class X>
Matrix<X> operator*(PivotMatrix, Matrix<X>);

//! \brief The decomposition \f$PA=LU\f$ of a matrix \f$A\f$, where \f$P\f$ is a permutation matrix,
//! \f$L\f$ is a unit lower-triangular matrix, and \f$U\f$ is an upper-triangular matrix.
//! \details The matrix \a LU stores the nonzero elements of \f$U\f$ in its upper triangle,
//! and the nontrivial elements of \f$L\f$ in its strict lower triangle.
//! \see Matrix
template<class X>
struct PLUMatrix {
    PivotMatrix P;
    Matrix<X> LU;
};

/** @brief Factors and pivot data of an orthogonal-triangular matrix decomposition. */
template<class X>
struct QRMatrix {
    Matrix<X> Q;
    Matrix<X> R;
};

/************ Matrix expressions *********************************************************/

// NOTE: Can't just use project(MatrixRow,Range) as the MatrixRow lifetime is too short
/** @brief View of selected columns of a matrix row. */
template<class M>
struct MatrixRowColumns
    : CovectorExpression<MatrixRowColumns<M>> {
  public:
    M& _A;
    SizeType _i;
    Range _js;

  public:
    typedef typename M::ScalarType ScalarType;
    /** @brief Construct a \c MatrixRowColumns from A, i, js. */
    MatrixRowColumns(M& A, SizeType i, Range js) : _A(A), _i(i), _js(js) {}
    /** @brief Return the number of elements. */
    SizeType size() const { return _js.size(); }
    /** @brief Return a zero with the element characteristics. */
    auto zero_element() const -> decltype(_A.zero_element()) { return _A.zero_element(); }
    /** @brief Return the selected element or component. */
    decltype(auto) operator[](SizeType j) { return _A[_i][_js[j]]; }
    /** @brief Return the selected element or component. */
    decltype(auto) operator[](SizeType j) const { return _A[_i][_js[j]]; }
    /** @brief Assign the supplied value and return this object. */
    MatrixRowColumns<M>& operator=(const Covector<ScalarType>& u) {
        for (SizeType j = 0; j != u.size(); ++j) {
            _A.set(_i, _js[j], u[j]);
        }
        return *this;
    }
};
/** @brief Compile-time predicate testing whether a type is covector expression. */
template<class M>
struct IsCovectorExpression<MatrixRowColumns<M>> : True {};

template<class M>
struct MatrixRow
    : public CovectorExpression<MatrixRow<M>> {
    M& _A;
    SizeType _i;

  public:
    typedef typename M::ScalarType ScalarType;
    /** @brief Construct a \c MatrixRow from A, i. */
    MatrixRow(M& A, SizeType i) : _A(A), _i(i) {}
    /** @brief Return the number of elements. */
    SizeType size() const { return _A.column_size(); }
    /** @brief Return a zero with the element characteristics. */
    auto zero_element() const -> decltype(_A.zero_element()) { return _A.zero_element(); }
    /** @brief Return the selected element or component. */
    auto operator[](SizeType j) const -> decltype(_A.at(_i, j)) { return _A.at(_i, j); }
    /** @brief Return the selected element or component. */
    auto operator[](SizeType j) -> decltype(_A.at(_i, j)) { return _A.at(_i, j); }
    /** @brief Return the selected element or component. */
    MatrixRowColumns<M> operator[](Range js) { return MatrixRowColumns<M>(_A, _i, js); }
    /** @brief Assign the supplied value and return this object. */
    MatrixRow<M>& operator=(const Covector<ScalarType>& u) {
        for (SizeType j = 0; j != u.size(); ++j) {
            _A.set(_i, j, u[j]);
        }
        return *this;
    }
};
/** @brief Compile-time predicate testing whether a type is covector expression. */
template<class M>
struct IsCovectorExpression<MatrixRow<M>> : True {};

/** @brief View of a matrix column. */
template<class M>
struct MatrixColumn
    : public VectorExpression<MatrixColumn<M>> {
    M& _A;
    SizeType _j;

  public:
    typedef typename M::ScalarType ScalarType;
    /** @brief Construct a \c MatrixColumn from A, j. */
    MatrixColumn(M& A, SizeType j) : _A(A), _j(j) {}
    /** @brief Return the number of elements. */
    SizeType size() const { return _A.row_size(); }
    /** @brief Return a zero with the element characteristics. */
    auto zero_element() const -> decltype(_A.zero_element()) { return _A.zero_element(); }
    /** @brief Return the selected element or component. */
    auto operator[](SizeType i) const -> decltype(_A.at(i, _j)) { return _A[i][_j]; }
    /** @brief Return the selected element or component. */
    auto operator[](SizeType i) -> decltype(_A.at(i, _j)) { return _A.at(i, _j); }
    /** @brief Convert to vector< scalar type >. */
    operator Vector<ScalarType>() const {
        Vector<ScalarType> r(size(), zero_element());
        for (SizeType i = 0; i != size(); ++i) {
            r[i] = _A.at(i, _j);
        }
        return r;
    }
    /** @brief Assign the supplied value and return this object. */
    template<class VE>
    MatrixColumn<M> operator=(const VectorExpression<VE>& ve) {
        for (SizeType i = 0; i != size(); ++i) {
            (*this)[i] = ve()[i];
        }
        return *this;
    }
    /** @brief Copy-construct the object from the supplied instance. */
    MatrixColumn(const MatrixColumn<M>&) = default;
    /** @brief Assign the supplied value and return this object. */
    MatrixColumn<M> operator=(const MatrixColumn<M>& mc) {
        return *this = static_cast<const VectorExpression<MatrixColumn<M>>&>(mc);
    }
};
/** @brief Compile-time predicate testing whether a type is vector expression. */
template<class M>
struct IsVectorExpression<MatrixColumn<M>> : True {};

/** @brief Lazy expression for the transpose of a matrix. */
template<class M>
struct MatrixTranspose {
    const M& _AT;

  public:
    typedef typename M::ScalarType ScalarType;
    /** @brief Construct a \c MatrixTranspose from AT. */
    MatrixTranspose(const M& AT) : _AT(AT) {}
    /** @brief Return the number of rows. */
    SizeType row_size() const { return _AT.column_size(); }
    /** @brief Return the number of columns. */
    SizeType column_size() const { return _AT.row_size(); }
    /** @brief Return a zero with the element characteristics. */
    ScalarType zero_element() const { return _AT.zero_element(); }
    /** @brief Return the element at the specified index. */
    const ScalarType& at(SizeType i, SizeType j) const { return _AT.at(j, i); }
    /** @brief Return the requested element or stored value. */
    const ScalarType& get(SizeType i, SizeType j) const { return _AT.at(j, i); }
};
/** @brief Compile-time predicate testing whether a type is matrix expression. */
template<class M>
struct IsMatrixExpression<MatrixTranspose<M>> : True {};

template<class M1, class M2>
struct MatrixMatrixProduct {
    M1 const& _A1;
    M2 const& _A2;

  public:
    typedef ArithmeticType<typename M1::ScalarType, typename M2::ScalarType> ScalarType;
    /** @brief Construct a \c MatrixMatrixProduct from A1, A2. */
    MatrixMatrixProduct(M1 const& A1, M2 const& A2) : _A1(A1), _A2(A2) {}
    /** @brief Return the number of rows. */
    SizeType row_size() const { return _A1.row_size(); }
    /** @brief Return the number of columns. */
    SizeType column_size() const { return _A2.column_size(); }
    /** @brief Return a zero with the element characteristics. */
    ScalarType zero_element() const { return _A1.zero_element() * _A2.zero_element(); }
    /** @brief Return the element at the specified index. */
    ScalarType at(SizeType i, SizeType j) const {
        ScalarType r = this->zero_element();
        for (SizeType k = 0; k != _A1.row_size(); ++k) {
            r += _A1.at(i, k) * _A2.at(k, j);
        }
        return r;
    }
};
/** @brief Compile-time predicate testing whether a type is matrix expression. */
template<class M1, class M2>
struct IsMatrixExpression<MatrixMatrixProduct<M1, M2>> : True {};

template<class M1, class V2>
struct MatrixVectorProduct {
    typedef ArithmeticType<typename M1::ScalarType, typename V2::ScalarType> ScalarType;

  public:
    M1 const& _A1;
    V2 const& _v2;
    /** @brief Construct a \c MatrixVectorProduct from A1, v2. */
    MatrixVectorProduct(M1 const& A1, V2 const& v2) : _A1(A1), _v2(v2) {}
    /** @brief Return the number of elements. */
    SizeType size() const { return _A1.row_size(); }
    /** @brief Return a zero with the element characteristics. */
    ScalarType zero_element() const { return _A1.zero_element() * _v2.zero_element(); }
    /** @brief Return the selected element or component. */
    ScalarType operator[](SizeType i) const {
        ScalarType r = this->zero_element();
        for (SizeType j = 0; j != _v2.size(); ++j) {
            r += _A1.at(i, j) * _v2.at(j);
        }
        return r;
    }
};
/** @brief Compile-time predicate testing whether a type is vector expression. */
template<class M1, class V2>
struct IsVectorExpression<MatrixVectorProduct<M1, V2>> : True {};

template<class M1, class X2>
struct MatrixScalarQuotient {
    const M1& _a1;
    const X2& _x2;

  public:
    typedef QuotientType<typename M1::ScalarType, X2> ScalarType;
    /** @brief Construct a \c MatrixScalarQuotient from a1, x2. */
    MatrixScalarQuotient(const M1& a1, const X2& x2) : _a1(a1), _x2(x2) {}
    /** @brief Return the number of rows. */
    SizeType row_size() const { return _a1.row_size(); }
    /** @brief Return the number of columns. */
    SizeType column_size() const { return _a1.column_size(); }
    /** @brief Return the element at the specified index. */
    auto at(SizeType i, SizeType j) const -> decltype(_a1.at(i, j) / _x2) { return _a1.at(i, j) / _x2; }
};
/** @brief Compile-time predicate testing whether a type is matrix expression. */
template<class M1, class X2>
struct IsMatrixExpression<MatrixScalarQuotient<M1, X2>> : True {};

//! \ingroup LinearAlgebraSubModule
//! \brief A view into a submatrix of a matrix of class \a M.
//! \see Matrix, Range
template<class M>
struct MatrixRange
    : public MatrixContainer<MatrixRange<M>> {
    M& _A;
    Range _rng1;
    Range _rng2;

  public:
    typedef typename M::ScalarType ScalarType;
    /** @brief Construct a \c MatrixRange from A, rng1, rng2. */
    MatrixRange(M& A, Range rng1, Range rng2) : _A(A), _rng1(rng1), _rng2(rng2) {}
    /** @brief Return the number of rows. */
    SizeType row_size() const { return _rng1.size(); }
    /** @brief Return the number of columns. */
    SizeType column_size() const { return _rng2.size(); }
    /** @brief Return a zero with the element characteristics. */
    ScalarType zero_element() const { return _A.zero_element(); }
    /** @brief Return the requested element or stored value. */
    ScalarType get(SizeType i, SizeType j) const { return _A.get(i + _rng1.start(), j + _rng2.start()); }
    /** @brief Return the selected element or component. */
    decltype(auto) operator[](SizeType i) { return _A[_rng1[i]][_rng2]; }
    /** @brief Replace the selected value. */
    Void set(SizeType i, SizeType j, const ScalarType& x) const { _A.set(i + _rng1.start(), j + _rng2.start(), x); }
    /** @brief Assign the supplied value and return this object. */
    template<class ME>
    MatrixRange<M>& operator=(const MatrixExpression<ME>& Ae) {
        ARIADNE_PRECONDITION(this->row_size() == Ae().row_size() && this->column_size() == Ae().column_size());
        for (SizeType i = 0; i != this->row_size(); ++i) {
            for (SizeType j = 0; j != this->column_size(); ++j) {
                this->set(i, j, Ae().get(i, j));
            }
        }
        return *this;
    }
};
/** @brief Compile-time predicate testing whether a type is matrix expression. */
template<class M>
struct IsMatrixExpression<MatrixRange<M>> : True {};

/** @brief View of one column over selected matrix rows. */
template<class M>
struct MatrixRowsColumn
    : VectorExpression<MatrixRowsColumn<M>> {
  public:
    M& _A;
    Range _is;
    SizeType _j;

  public:
    typedef typename M::ScalarType ScalarType;
    /** @brief Construct a \c MatrixRowsColumn from A, is, j. */
    MatrixRowsColumn(M& A, Range is, SizeType j) : _A(A), _is(is), _j(j) {}
    /** @brief Return the number of elements. */
    SizeType size() const { return _is.size(); }
    /** @brief Return a zero with the element characteristics. */
    auto zero_element() const -> decltype(_A.zero_element()) { return _A.zero_element(); }
    /** @brief Return the selected element or component. */
    decltype(auto) operator[](SizeType i) { return _A[_is[i]][_j]; }
    /** @brief Return the selected element or component. */
    decltype(auto) operator[](SizeType i) const { return _A[_is[i]][_j]; }
    /** @brief Assign the supplied value and return this object. */
    MatrixRowsColumn<M>& operator=(const Vector<ScalarType>& v) {
        for (SizeType i = 0; i != v.size(); ++i) {
            _A.set(_is[i], _j, v[i]);
        }
        return *this;
    }
};
/** @brief Compile-time predicate testing whether a type is vector expression. */
template<class M>
struct IsVectorExpression<MatrixRowsColumn<M>> : True {};

/** @brief View of a selected range of matrix rows. */
template<class M>
struct MatrixRows {
  public:
    M& _A;
    Range _is;

  public:
    typedef typename M::ScalarType ScalarType;
    /** @brief Construct a \c MatrixRows from A, is. */
    MatrixRows(M& A, Range is) : _A(A), _is(is) {}
    /** @brief Return the number of rows. */
    SizeType row_size() const { return _is.size(); }
    /** @brief Return the number of columns. */
    SizeType column_size() const { return _A.column_size(); }
    /** @brief Return a zero with the element characteristics. */
    auto zero_element() const -> decltype(_A.zero_element()) { return _A.zero_element(); }
    // Note: Can't project to VectorExpression below since j in MatrixColumn(_A,j) would be destroyed before use
    /** @brief Return the selected element or component. */
    MatrixRowsColumn<M> operator[](SizeType j) { return MatrixRowsColumn<M>(_A, _is, j); }
    /** @brief Return the selected element or component. */
    MatrixRange<M> operator[](Range js) { return MatrixRange<M>(_A, _is, js); }
    /** @brief Assign the supplied value and return this object. */
    MatrixRows<M>& operator=(const Matrix<ScalarType>& B) {
        for (SizeType i = 0; i != B.row_size(); ++i) {
            SizeType p_i = _is[i];
            for (SizeType j = 0; j != B.column_size(); ++j) {
                _A.set(p_i, j, B.get(i, j));
            }
        }
        return *this;
    }
};
/** @brief Compile-time predicate testing whether a type is matrix expression. */
template<class M>
struct IsMatrixExpression<MatrixRows<M>> : True {};

#ifndef DOXYGEN
template<class X>
inline MatrixRows<const Matrix<X>> Matrix<X>::operator[](Range is) const {
    return MatrixRows<const Matrix<X>>(*this, is);
}
template<class X>
inline MatrixRows<Matrix<X>> Matrix<X>::operator[](Range is) {
    return MatrixRows<Matrix<X>>(*this, is);
}
#endif

/** @brief Test equality of the operands. */
template<AMatrixExpression M1, AMatrixExpression M2>
inline auto operator==(M1 const& A1, M2 const& A2) -> decltype(declval<ScalarType<M1>>() == declval<ScalarType<M2>>()) {
    typedef ScalarType<M1> X1;
    typedef ScalarType<M2> X2;
    return Matrix<X1>(A1) == Matrix<X2>(A2);
}

/* Dispatching Matrix expression template operators


template<AMatrix M> inline
MatrixScalarQuotient<M,typename M::ScalarType> operator/(const M& A1, typename M::ScalarType const& x2) {
    return MatrixScalarQuotient<M,typename M::ScalarType>(A1,x2); }

template<class X1, class X2> inline MatrixVectorProduct<X1,X2> operator*(Matrix<X1> const& A1, Vector<X2> const& v2) {
    return MatrixVectorProduct<X1,X2>(A1,v2);
}

template<class X1, AVectorExpression V2> inline MatrixVectorProduct<X1,ScalarType<V2>> operator*(Matrix<X1> const& A1, V2 const& v2) {
    typedef typename V2::ScalarType X2; return MatrixVectorProduct<X1,X2>(A1,Vector<X2>(v2));
}

*/

/************ Matrix inline *********************************************************/

template<class X>
inline Matrix<X>::~Matrix() {
}

template<class X>
inline Matrix<X>::Matrix(SizeType m, SizeType n, const X& x)
    : _rs(m), _cs(n), _ary(m * n, x) {
}

template<class X>
inline Matrix<X>::Matrix(SizeType m, SizeType n, Ariadne::CharacteristicsType<X> prs)
    : _rs(m), _cs(n), _ary(m * n, prs) {
}

template<class X>
inline Matrix<X> Matrix<X>::zero(SizeType m, SizeType n, Ariadne::CharacteristicsType<X> prs) {
    if constexpr (Constructible<X, decltype(prs)>) {
        auto z = X(prs);
        return Matrix<X>(m, n, z);
    } else {
        auto z = std::make_from_tuple<X>(prs);
        return Matrix<X>(m, n, z);
    }
}

template<class X>
inline Matrix<X> Matrix<X>::identity(SizeType n, Ariadne::CharacteristicsType<X> prs) {
    Matrix<X> A = Matrix<X>::zero(n, n, prs);
    for (SizeType i = 0; i != n; ++i) {
        A.at(i, i) = 1;
    }
    return A;
}

template<class X>
inline Void Matrix<X>::resize(SizeType m, SizeType n) {
    if (m * n != _rs * _cs) {
        _ary.resize(m * n);
    }
    _rs = m;
    _cs = n;
}

template<class X>
inline Ariadne::CharacteristicsType<X> Matrix<X>::element_characteristics() const {
    return _ary.element_characteristics();
}

template<class X>
inline X Matrix<X>::zero_element() const {
    return make_from_characteristics<X>(_ary.element_characteristics());
}

template<class X>
inline Void Matrix<X>::_check_data_access(SizeType i, SizeType j) const {
    ARIADNE_PRECONDITION_MSG(i < this->row_size() && j < this->column_size(), "A=" << *this << " i=" << i << " j=" << j);
}

#ifndef DOXYGEN
template<class X>
inline MatrixRow<const Matrix<X>> Matrix<X>::operator[](SizeType i) const {
    return MatrixRow<const Matrix<X>>(*this, i);
}
template<class X>
inline MatrixRow<Matrix<X>> Matrix<X>::operator[](SizeType i) {
    return MatrixRow<Matrix<X>>(*this, i);
}
#endif

template<class X>
inline SizeType Matrix<X>::row_size() const {
    return this->_rs;
}

template<class X>
inline SizeType Matrix<X>::column_size() const {
    return this->_cs;
}

template<class X>
inline const X& Matrix<X>::at(SizeType i, SizeType j) const {
    this->_check_data_access(i, j);
    return this->_ary[i * this->_cs + j];
}

template<class X>
inline ElementReference<X>& Matrix<X>::at(SizeType i, SizeType j) {
    this->_check_data_access(i, j);
    return this->_ary[i * this->_cs + j];
}

template<class X>
inline Void Matrix<X>::set(SizeType i, SizeType j, const X& c) {
    this->_ary[i * this->_cs + j] = c;
}

template<class X>
inline const X& Matrix<X>::get(SizeType i, SizeType j) const {
    return this->_ary[i * this->_cs + j];
}

template<class X>
inline const X* Matrix<X>::begin() const {
    return this->_ary.begin();
}

template<class X>
inline OutputStream& operator<<(OutputStream& os, const Matrix<X>& A) {
    A._write(os);
    return os;
}

template<class X>
OutputStream& Matrix<X>::_write(OutputStream& os) const {
    const Matrix<X>& A = *this;
    if (A.row_size() == 0 || A.column_size() == 0) {
        os << "[";
    }
    for (SizeType i = 0; i != A.row_size(); ++i) {
        for (SizeType j = 0; j != A.column_size(); ++j) {
            os << (j == 0 ? (i == 0 ? "[" : "; ") : ",") << A.at(i, j);
        }
    }
    return os << "]";
}

/** @brief Project onto the selected coordinates. */
template<class M>
inline MatrixRange<const M> project(const MatrixExpression<M>& Ae, Range rw_rng, Range cl_rng) {
    return MatrixRange<const M>(Ae(), rw_rng, cl_rng);
}

/** @brief Project onto the selected coordinates. */
template<class X>
inline MatrixRange<Matrix<X>> project(Matrix<X>& A, Range rw_rng, Range cl_rng) {
    return MatrixRange<Matrix<X>>(A, rw_rng, cl_rng);
}

/** @brief Return the selected matrix column. */
template<class M>
inline MatrixColumn<const M> column(const M& A, SizeType j) {
    return MatrixColumn<const M>(A, j);
}

/** @brief Return the selected matrix row. */
template<class M>
inline MatrixRow<const M> row(const M& A, SizeType j) {
    return MatrixRow<const M>(A, j);
}

#ifdef ARIADNE_UNDEF
template<class X>
Matrix<X>& Matrix<X>::operator=(const MatrixMatrixProduct<X, X>& A1mulA2) {
    const Matrix<X>& A1 = A1mulA2._a1;
    const Matrix<X>& A2 = A1mulA2._a2;
    if (this == &A1 || this == &A2) {
        Matrix<X> A0(A1.row_size(), A2.column_size());
        _mul_assign(A0, A1, A2);
        *this = std::move(A0);
    } else {
        Matrix<X>& A0 = *this;
        A0.resize(A1.row_size(), A2.column_size());
        _mul_assign(A0, A1, A2);
    }
    return *this;
}
#endif

template<class X>
template<AMatrixExpressionOver<X> M>
Matrix<X>::Matrix(const M& A)
    : Matrix(A.row_size(), A.column_size(), A.zero_element()) {
    this->operator=(A);
}

template<class X>
template<AMatrixExpression M>
    requires ExplicitlyConvertible<typename M::ScalarType, X>
Matrix<X>::Matrix(const M& A) : Matrix(A.row_size(), A.column_size(), X(A.zero_element())) {
    for (SizeType i = 0; i != this->row_size(); ++i) {
        for (SizeType j = 0; j != this->column_size(); ++j) {
            this->at(i, j) = X(A.get(i, j));
        }
    }
}

template<class X>
template<AMatrixExpression M, class... PRS>
    requires Constructible<X, typename M::ScalarType, PRS...>
Matrix<X>::Matrix(const M& A, PRS... prs) : Matrix(A.row_size(), A.column_size(), X(A.zero_element(), prs...)) {
    for (SizeType i = 0; i != this->row_size(); ++i) {
        for (SizeType j = 0; j != this->column_size(); ++j) {
            this->at(i, j) = X(A.get(i, j), prs...);
        }
    }
}

template<class X>
template<AMatrixExpressionOver<X> M>
Matrix<X>& Matrix<X>::operator=(const M& A) {
    this->resize(A.row_size(), A.column_size());
    for (SizeType i = 0; i != this->row_size(); ++i) {
        for (SizeType j = 0; j != this->column_size(); ++j) {
            this->at(i, j) = A.get(i, j);
        }
    }
    return *this;
}

/** @brief Write the value to the output stream. */
template<AMatrixExpression M>
inline OutputStream& operator<<(OutputStream& os, const M& A) {
    return os << Matrix<ScalarType<M>>(A);
}

template<class X>
template<class M>
Matrix<X>& Matrix<X>::operator+=(const M& A) {
    for (SizeType i = 0; i != this->row_size(); ++i) {
        for (SizeType j = 0; j != this->column_size(); ++j) {
            this->at(i, j) += A.get(i, j);
        }
    }
    return *this;
}

template<class X>
template<class M>
Matrix<X>& Matrix<X>::operator-=(const M& A) {
    for (SizeType i = 0; i != this->row_size(); ++i) {
        for (SizeType j = 0; j != this->column_size(); ++j) {
            this->at(i, j) -= A.get(i, j);
        }
    }
    return *this;
}

template<class X0, class X1, class X2>
Void _mul_assign(Matrix<X0>& A0, const Matrix<X1>& A1, const Matrix<X2>& A2) {
    for (SizeType i = 0; i != A0.row_size(); ++i) {
        for (SizeType j = 0; j != A0.column_size(); ++j) {
            A0.at(i, j) = 0;
            for (SizeType k = 0; k != A1.column_size(); ++k) {
                A0.at(i, j) += A1.at(i, k) * A2.at(k, j);
            }
        }
    }
}

/** @brief Provide matrix operations for the supported operand types. */
struct ProvideMatrixOperations {
    /** @brief Return the sum or unary positive value. */
    template<class X>
    friend inline Matrix<X> operator+(Matrix<X> A) {
        return A;
    }

    /** @brief Return the difference or additive inverse. */
    template<class X>
    friend inline Matrix<X> operator-(Matrix<X> A) {
        for (SizeType i = 0; i != A.row_size(); ++i) {
            for (SizeType j = 0; j != A.column_size(); ++j) {
                A[i][j] = -A[i][j];
            }
        }
        return A;
    }

    /** @brief Return the sum or unary positive value. */
    template<class X1, class X2>
    friend inline Matrix<SumType<X1, X2>> operator+(const Matrix<X1>& A1, const Matrix<X2>& A2) {
        ARIADNE_PRECONDITION(A1.row_size() == A2.row_size());
        ARIADNE_PRECONDITION(A1.column_size() == A2.column_size());
        Matrix<SumType<X1, X2>> R(A1.row_size(), A1.column_size(), A1.zero_element() + A2.zero_element());
        for (SizeType i = 0; i != A1.row_size(); ++i) {
            for (SizeType j = 0; j != A1.column_size(); ++j) {
                R[i][j] = A1[i][j] + A2[i][j];
            }
        }
        return R;
    }

    /** @brief Return the difference or additive inverse. */
    template<class X1, class X2>
    friend inline Matrix<DifferenceType<X1, X2>> operator-(const Matrix<X1>& A1, const Matrix<X2>& A2) {
        ARIADNE_PRECONDITION(A1.row_size() == A2.row_size());
        ARIADNE_PRECONDITION(A1.column_size() == A2.column_size());
        Matrix<DifferenceType<X1, X2>> R(A1.row_size(), A1.column_size(), A1.zero_element() - A2.zero_element());
        for (SizeType i = 0; i != A1.row_size(); ++i) {
            for (SizeType j = 0; j != A1.column_size(); ++j) {
                R[i][j] = A1[i][j] - A2[i][j];
            }
        }
        return R;
    }

    /** @brief Return the product. */
    template<class X1, class X2>
    friend inline Matrix<ProductType<Scalar<X1>, X2>> operator*(X1 const& s1, const Matrix<X2>& A2) {
        Matrix<ProductType<X1, X2>> R(A2.row_size(), A2.column_size(), s1 * A2.zero_element());
        for (SizeType i = 0; i != A2.row_size(); ++i) {
            for (SizeType j = 0; j != A2.column_size(); ++j) {
                R[i][j] = s1 * A2[i][j];
            }
        }
        return R;
    }

    /** @brief Return the product. */
    template<class X1, class X2>
    friend inline Matrix<ProductType<X1, Scalar<X2>>> operator*(const Matrix<X1>& A1, X2 const& s2) {
        Matrix<ProductType<X1, X2>> R(A1.row_size(), A1.column_size(), A1.zero_element() * s2);
        for (SizeType i = 0; i != A1.row_size(); ++i) {
            for (SizeType j = 0; j != A1.column_size(); ++j) {
                R[i][j] = A1[i][j] * s2;
            }
        }
        return R;
    }

    /** @brief Return the quotient. */
    template<class X1, class X2>
    friend inline Matrix<QuotientType<X1, Scalar<X2>>> operator/(const Matrix<X1>& A1, X2 const& s2) {
        Matrix<QuotientType<X1, X2>> R(A1.row_size(), A1.column_size(), A1.zero_element() / s2);
        for (SizeType i = 0; i != A1.row_size(); ++i) {
            for (SizeType j = 0; j != A1.column_size(); ++j) {
                R[i][j] = A1[i][j] / s2;
            }
        }
        return R;
    }

    /** @brief Multiply by the operand in place. */
    template<class X1, class X2>
    friend inline Matrix<InplaceProductType<X1, X2>>& operator*=(Matrix<X1>& A1, X2 const& s2) {
        for (SizeType i = 0; i != A1.row_size(); ++i) {
            for (SizeType j = 0; j != A1.column_size(); ++j) {
                A1[i][j] *= s2;
            }
        }
        return A1;
    }

    /** @brief Divide by the operand in place. */
    template<class X1, class X2>
    friend inline Matrix<InplaceQuotientType<X1, X2>>& operator/=(Matrix<X1>& A1, X2 const& s2) {
        for (SizeType i = 0; i != A1.row_size(); ++i) {
            for (SizeType j = 0; j != A1.column_size(); ++j) {
                A1[i][j] /= s2;
            }
        }
        return A1;
    }

    // template<class X1, class X2> friend inline MatrixMatrixProduct<X1,X2> operator*(Matrix<X1> const& A1, Matrix<X2> const& A2) {
    //     return MatrixMatrixProduct<X1,X2>(A1,A2); }

    /** @brief Return the product. */
    template<class X1, class X2>
    friend Matrix<ArithmeticType<X1, X2>> operator*(const Matrix<X1>& A1, const Matrix<X2>& A2) {
        typedef ArithmeticType<X1, X2> X0;
        ARIADNE_PRECONDITION(A1.column_size() == A2.row_size());
        Matrix<X0> A0(A1.row_size(), A2.column_size(), A1.zero_element() * A2.zero_element());
        for (SizeType i = 0; i != A0.row_size(); ++i) {
            for (SizeType j = 0; j != A0.column_size(); ++j) {
                for (SizeType k = 0; k != A1.column_size(); ++k) {
                    A0.at(i, j) += A1.at(i, k) * A2.at(k, j);
                }
            }
        }
        return A0;
    }

    /** @brief Return the product. */
    template<class X1, class X2>
    friend Vector<ArithmeticType<X1, X2>> operator*(const Matrix<X1>& A1, const Vector<X2>& v2) {
        typedef ArithmeticType<X1, X2> X0;
        ARIADNE_PRECONDITION(A1.column_size() == v2.size());
        Vector<X0> v0(A1.row_size(), A1.zero_element() * v2.zero_element());
        for (SizeType i = 0; i != v0.size(); ++i) {
            for (SizeType j = 0; j != v2.size(); ++j) {
                v0.at(i) += A1.at(i, j) * v2.at(j);
            }
        }
        return v0;
    }

    /** @brief Return the product. */
    template<class X1, class X2>
    friend Covector<ArithmeticType<X1, X2>> operator*(const Covector<X1>& u1, const Matrix<X2>& A2) {
        typedef ArithmeticType<X1, X2> X0;
        ARIADNE_PRECONDITION(u1.size() == A2.row_size());
        Covector<X0> u0(A2.column_size(), u1.zero_element() * A2.zero_element());
        for (SizeType j = 0; j != u0.size(); ++j) {
            for (SizeType i = 0; i != u1.size(); ++i) {
                u0.at(j) += u1.at(i) * A2.at(i, j);
            }
        }
        return u0;
    }

    /** @brief Return the product. */
    template<class X1, class X2>
    friend Matrix<ArithmeticType<X1, X2>> operator*(const Matrix<X1>& A1, const Transpose<Matrix<X2>>& A2) {
        typedef ArithmeticType<X1, X2> X0;
        ARIADNE_PRECONDITION(A1.column_size() == A2.row_size());
        Matrix<X0> A0(A1.row_size(), A2.column_size(), A1.zero_element() * A2.zero_element());
        for (SizeType i = 0; i != A0.row_size(); ++i) {
            for (SizeType j = 0; j != A0.column_size(); ++j) {
                for (SizeType k = 0; k != A1.column_size(); ++k) {
                    A0.at(i, j) += A1.at(i, k) * A2.at(k, j);
                }
            }
        }
        return A0;
    }

    /** @brief Return the product. */
    template<class X1, class X2>
    friend Matrix<ArithmeticType<X1, X2>> operator*(const Transpose<Matrix<X1>>& A1, const Matrix<X2>& A2) {
        const Matrix<X1>& A1T = A1._AT;
        ARIADNE_PRECONDITION(A1T.row_size() == A2.row_size());
        Matrix<ArithmeticType<X1, X2>> A0(A1T.column_size(), A2.column_size(), A1.zero_element() * A2.zero_element());
        for (SizeType i = 0; i != A1T.column_size(); ++i) {
            for (SizeType j = 0; j != A2.column_size(); ++j) {
                for (SizeType k = 0; k != A1T.row_size(); ++k) {
                    A0.at(i, j) += A1T.at(k, i) * A2.at(k, j);
                }
            }
        }
        return A0;
    }

    /** @brief Return the product. */
    template<class X1, class X2>
    friend Vector<ArithmeticType<X1, X2>> operator*(const MatrixTranspose<Matrix<X1>>& A1, const Vector<X2>& v2) {
        const Matrix<X1>& A1T = A1._AT;
        ARIADNE_PRECONDITION(A1T.row_size() == v2.size());
        Vector<ArithmeticType<X1, X2>> v0(A1T.column_size(), A1.zero_element() * v2.zero_element());
        for (SizeType i = 0; i != v0.size(); ++i) {
            for (SizeType j = 0; j != v2.size(); ++j) {
                v0.at(i) += A1T.at(j, i) * v2.at(j);
            }
        }
        return v0;
    }

    /** @brief Multiply by the operand in place. */
    template<class X>
    friend inline Matrix<X>& operator*=(Matrix<X>& A, const typename Matrix<X>::ScalarType& s) {
        for (SizeType i = 0; i != A.row_size(); ++i) {
            for (SizeType j = 0; j != A.column_size(); ++j) {
                A.at(i, j) *= s;
            }
        }
        return A;
    }

    /** @brief Test equality of the operands. */
    template<class X1, class X2>
    friend inline auto operator==(const Matrix<X1>& A1, const Matrix<X2>& A2) -> decltype(declval<X1>() == declval<X2>()) {
        if (A1.row_size() != A2.row_size() || A1.column_size() != A2.column_size()) {
            return false;
        }
        decltype(declval<X1>() == declval<X2>()) r = true;
        for (SizeType i = 0; i != A1.row_size(); ++i) {
            for (SizeType j = 0; j != A1.column_size(); ++j) {
                r = r and (A1.at(i, j) == A2.at(i, j));
            }
        }
        return r;
    }

    /** @brief Return the norm. */
    template<class X>
    friend UniformMatrixNormType<X> norm(const Matrix<X>& A) {
        typedef UniformMatrixNormType<X> R;
        UniformMatrixNormType<X> r = abs(A.zero_element());
        for (SizeType i = 0; i != A.row_size(); ++i) {
            R s = abs(A.zero_element());
            for (SizeType j = 0; j != A.column_size(); ++j) {
                s += abs(A.at(i, j));
            }
            r = max(r, s);
        }
        return r;
    }
};

template<class X>
template<class... PRS>
    requires Constructible<X, ExactDouble, PRS...>
Matrix<X>::Matrix(InitializerList<InitializerList<ExactDouble>> lst, PRS... prs)
    : _rs(lst.size()), _cs(lst.begin()->size()), _ary(_rs * _cs, prs...) {
    typename InitializerList<InitializerList<ExactDouble>>::const_iterator row_iter = lst.begin();
    for (SizeType i = 0; i != this->row_size(); ++i, ++row_iter) {
        ARIADNE_PRECONDITION(row_iter->size() == this->column_size());
        typename InitializerList<ExactDouble>::const_iterator col_iter = row_iter->begin();
        for (SizeType j = 0; j != this->column_size(); ++j, ++col_iter) {
            this->at(i, j) = X(*col_iter, prs...);
        }
    }
}

template<class X>
template<class... PRS>
    requires Constructible<X, Dbl, PRS...>
Matrix<X>::Matrix(InitializerList<InitializerList<Dbl>> lst, PRS... prs)
    : _rs(lst.size()), _cs(lst.begin()->size()), _ary(_rs * _cs, prs...) {
    typename InitializerList<InitializerList<Dbl>>::const_iterator row_iter = lst.begin();
    for (SizeType i = 0; i != this->row_size(); ++i, ++row_iter) {
        ARIADNE_PRECONDITION(row_iter->size() == this->column_size());
        typename InitializerList<Dbl>::const_iterator col_iter = row_iter->begin();
        for (SizeType j = 0; j != this->column_size(); ++j, ++col_iter) {
            this->at(i, j) = X(*col_iter, prs...);
        }
    }
}

template<class X>
template<class G>
    requires InvocableReturning<X, G, SizeType, SizeType>
Matrix<X>::Matrix(SizeType m, SizeType n, const G& g)
    : _rs(m), _cs(n), _ary(m * n, [&](SizeType k) {SizeType i=k/n; SizeType j=k-i*n; return g(i,j); }, characteristics((assert(m != 0 && n != 0), nul(g(0, 0))))) {
}

template<class X>
template<class... PRS>
    requires Constructible<X, Nat, PRS...>
auto Matrix<X>::zero(SizeType m, SizeType n, PRS... prs) -> Matrix<X> {
    return Matrix<X>(m, n, X(0u, prs...));
}

template<class X>
template<class... PRS>
    requires Constructible<X, Nat, PRS...>
auto Matrix<X>::identity(SizeType n, PRS... prs) -> Matrix<X> {
    Matrix<X> I(n, n, X(0u, prs...));
    for (SizeType i = 0; i != n; ++i) {
        I.at(i, i) = 1u;
    }
    return I;
}

template<class X>
template<AssignableTo<X> Y>
Void Matrix<X>::set(SizeType i, SizeType j, const Y& y) {
    this->at(i, j) = y;
}

/** @brief Return the midpoint. */
Rational midpoint(Rational);
/** @brief Return the midpoint. */
template<class X>
Matrix<MidpointType<X>> midpoint(const Matrix<X>&);
/** @brief Return the rational matrix unchanged as its exact midpoint matrix. */
template<>
Matrix<Rational> midpoint<Rational>(const Matrix<Rational>&);
template<class X>
Matrix<SingletonType<X>> cast_singleton(const Matrix<X>&);
template<class X>
Matrix<ExactType<X>> cast_exact(const Matrix<X>&);

//! \relates Matrix \brief Join two matrices vertically
template<class X>
Matrix<X> join(const Matrix<X>& A1, const Matrix<X>& A2);
template<class X>
Matrix<X> join(const Matrix<X>& A1, const Covector<X>& u2);
template<class X>
Matrix<X> join(const Covector<X>& u1, const Matrix<X>& A2);
//! \relates Matrix \brief Join two matrices horizontally
template<class X>
Matrix<X> cojoin(const Matrix<X>& A1, const Matrix<X>& A2);
template<class X>
Matrix<X> cojoin(const Matrix<X>& A1, const Vector<X>& u2);
template<class X>
Matrix<X> cojoin(const Vector<X>& u1, const Matrix<X>& A2);

//! \relates Matrix \brief Construct transpose
template<class X>
inline Transpose<Matrix<X>> transpose(const Matrix<X>& A) { return Transpose<Matrix<X>>(A); }

//! \relates Matrix \brief Compute the inverse of \f$A\f$.
template<class X>
Matrix<ArithmeticType<X>> inverse(const Matrix<X>& A);
//! \brief Solve the linear equation \f$Ax=B\f$ for \f$x\f$. \relates Matrix
template<class X1, class X2>
Vector<ArithmeticType<X1, X2>> solve(const Matrix<X1>& A, const Vector<X2>& b);
//! \brief Solve the linear equations \f$AX=B\f$ for matrix \f$X\f$. \relates Matrix
template<class X1, class X2>
Matrix<ArithmeticType<X1, X2>> solve(const Matrix<X1>& A, const Matrix<X2>& B);

//! \brief Compute the inverse of \a A using lower/upper triangular factorization.
//! \relates Matrix PLUMatrix
template<class X>
Matrix<X> lu_inverse(const Matrix<X>& A);
//! \brief Solve the linear equations \f$AX=B\f$ for matrix \f$X\f$ using lower/upper triangular factorization.
//! \relates Matrix \see PLUMatrix
template<class X>
Matrix<X> lu_solve(const Matrix<X>& A, const Matrix<X>& B);
//! \brief Solve the linear equation \f$Ax=b\f$ using lower/upper triangular factorization.
//! \relates Matrix \see PLUMatrix
template<class X>
Vector<X> lu_solve(const Matrix<X>& A, const Vector<X>& b);
//! \brief Compute the inverse of \a A using Gauss-Seidel iteration. \relates Matrix
template<class X>
Matrix<X> gs_inverse(const Matrix<X>& A);
//! \brief Solve the linear equations \f$AX=B\f$ for \f$X\f$ using Gauss-Seidel iteration. \relates Matrix
template<class X>
Matrix<X> gs_solve(const Matrix<X>& A, const Matrix<X>& B);
//! \brief Solve the linear equation \f$Ax=b\f$ for \f$x\f$ using Gauss-Seidel iteration. \relates Matrix
template<class X>
Vector<X> gs_solve(const Matrix<X>& A, const Vector<X>& b);

// Use Gauss-Seidel iteration hotstarted by iX
/** @brief Solve the linear system using Gauss–Seidel iteration. */
template<class X>
Vector<X> gs_solve(const Matrix<X>& A, const Vector<X>& b, Vector<X> iX);
/** @brief Perform one Gauss–Seidel iteration step. */
template<class X>
Void gs_step(const Matrix<X>& A, const Vector<X>& b, Vector<X>& iX);

// Compute an LU decomposition
template<class X>
Tuple<PivotMatrix, Matrix<X>, Matrix<X>> triangular_decomposition(const Matrix<X>& A);
// Compute an QR decomposition
template<class X>
Tuple<Matrix<X>, Matrix<X>> gram_schmidt_orthogonalisation(const Matrix<X>& A);
//! \brief Compute matrices O and R such that A=OR, O has orthogonal columns, R is such that the absolute values of the elements in each row sums to a value at most 1.
//! If A is m×n with m≤n, then O is m×m and R is m×n, while if m≥n, then O is m×n and R is n×n
template<class X>
Tuple<Matrix<X>, Matrix<X>> orthogonal_decomposition(const Matrix<X>& A);

//! \brief Logarithmic norm induced by the vector infinity norm.
//! \details max_i (a_ii + sum_(j!=i) |a_ij|). For validated
//! bounds, mag() and the outward sums give an upper bound valid
//! for every real matrix represented by A. This is not the
//! spectral abscissa and may be positive for a stable matrix.
//! \pre A is square.
//! \see log_norm_1, weighted_log_norm, log_norm_2_upper.
template<class X>
decltype(declval<X>() + mag(declval<X>())) log_norm(const Matrix<X>& A) {
    ARIADNE_PRECONDITION(A.row_size() == A.column_size());
    typedef decltype(declval<X>() + mag(declval<X>())) R;
    R r = A.zero_element();
    r = -inf;
    for (SizeType i = 0; i != A.row_size(); ++i) {
        R t = A[i][i];
        for (SizeType j = 0; j != A.column_size(); ++j) {
            if (j != i) {
                t += mag(A[i][j]);
            }
        }
        r = max(r, t);
    }
    return r;
}

template<class X>
using RowNormType = decltype(abs(declval<X>()) + abs(declval<X>()));

template<class X>
Vector<RowNormType<X>> row_norms(const Matrix<X>& A);
/** @brief Scale matrix rows to the normalization used by the solver. */
template<class X>
Matrix<X> normalise_rows(const Matrix<X>& A);

/** @brief Return the triangular factor of the matrix decomposition. */
Tuple<Matrix<FloatDPApproximation>, PivotMatrix> triangular_factor(const Matrix<FloatDPApproximation>& A);
/** @brief Return the triangular multiplier used in elimination. */
Matrix<FloatDPApproximation> triangular_multiplier(const Matrix<FloatDPApproximation>& A);

//!@{
//! \name Validated linear independence

//! \ingroup LinearAlgebraSubModule
//! \brief Rigorous classification of independence of interval matrix rows or columns.
//! \details INDEPENDENT means *every* real matrix represented by the input
//! has independent selected vectors; DEPENDENT means *every* represented
//! matrix has dependent selected vectors. INDETERMINATE means neither
//! universal claim was established. A zero-length family of vectors is
//! independent by convention. The classification is not a numerical
//! estimate of rank and uses no singular-value or pivot threshold.
enum class LinearIndependenceStatus {
    INDEPENDENT,  //!< All admissible real matrices have independent selected vectors.
    DEPENDENT,    //!< All admissible real matrices have dependent selected vectors.
    INDETERMINATE //!< Neither statement could be certified.
};

//! \ingroup LinearAlgebraSubModule
//! \brief Certify linear independence of the rows of an interval matrix.
//! \param A An m-by-n matrix with validated interval coefficients.
//! \return INDEPENDENT if every admissible real matrix has row rank m;
//! DEPENDENT if every admissible real matrix has row rank less than m;
//! otherwise INDETERMINATE.
//! \details Computes an interval enclosure of the Gram matrix A*A^T.
//! Each real Gram matrix is positive semidefinite and is positive definite
//! exactly when the original rows are linearly independent. The Gram
//! matrix is passed to validated_positive_definiteness(). If m>n,
//! dependence is certified immediately from dimension. For m=0,
//! independence holds vacuously even if n>0. Squared diagonal terms use
//! interval sqr() to avoid the dependency error of multiplying the same
//! interval by itself. Interval overestimation can make the answer
//! INDETERMINATE even when the real rows are all independent.
//! No numerical rank threshold is introduced.
//! \par Reference
//! G. H. Golub and C. F. Van Loan, \em Matrix \em Computations,
//! 4th ed., Johns Hopkins University Press, 2013, normal equations,
//! Gram matrices and full-rank conditions.
LinearIndependenceStatus validated_independent_rows(
    const Matrix<FloatDPBounds>& A);

//! \ingroup LinearAlgebraSubModule
//! \brief Certify linear independence of the columns of an interval matrix.
//! \param A An m-by-n matrix with validated interval coefficients.
//! \return INDEPENDENT if every admissible real matrix has column rank n;
//! DEPENDENT if every admissible real matrix has column rank less than n;
//! otherwise INDETERMINATE.
//! \details Computes an interval enclosure of A^T*A and certifies its
//! positive definiteness. If n>m, dependence follows from dimension.
//! Zero columns are independent vacuously. This is a sound, possibly
//! inconclusive test; it is not a general-purpose null-space computation.
//! \see validated_independent_rows
LinearIndependenceStatus validated_independent_columns(
    const Matrix<FloatDPBounds>& A);
//!@}

} // namespace Ariadne

#endif
