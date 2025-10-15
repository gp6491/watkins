#include "matrix.h"
#include <cmath>

Matrix::Matrix(int m, int n){
    this->m = m;
    this->n = n;
    matrix = new double* [m];

    for(size_t i =0; i<m; i++){
        matrix[i] = new double [n];
        for (size_t j = 0; j<n; j++){
            matrix[i][j] = 0;
        }
    }

    set_flags(NULL, NULL, NULL, m==n);
}

Matrix::Matrix(int m, int n, double mat[]){
    this->m = m;
    this->n = n;
    int counter = 0;

    matrix = new double* [m];
    for(size_t i =0; i<m; i++){
        matrix[i] = new double [n];
        for (size_t j = 0; j<n; j++){
            matrix[i][j] = mat[counter];
            counter++;
        }
    }

    this->matrix = matrix;
    
    set_flags(NULL, NULL, NULL, m==n);
}

Matrix::Matrix(const Matrix& mat): Matrix(mat.m, mat.n){
    for (size_t i = 0; i<m; i++){
        for (size_t j=0; j<n; j++){
            matrix[i][j] = mat.matrix[i][j];
        }
    }

    set_flags(mat.lower, mat.upper, mat.diag, mat.square);
}

void Matrix::print() const {
    print(std::cout);
}

void Matrix::print(std::ostream& out) const{
    int width = 2.5 * PRECISION;
    out << std::setprecision(PRECISION) << std::showpoint << std::fixed;
    for (size_t i = 0; i<m; i++){
        out << "[";
        for (size_t j = 0; j<n; j++){
            out << std::setw(width) << matrix[i][j];
        }
        out << "]" << std::endl;
    }
    out << std::endl;
}

void Matrix::copy(Matrix other){
    assertm(m == other.m && n == other.n, "shapes mismatch.");
    for (size_t i=0; i<m; i++){
        for (size_t j=0; j<n; j++){
            matrix[i][j] = other[i][j];
        }
    }
}

Matrix Matrix::operator*(Matrix other){
    assertm(n == other.m, "Shapes mismatch!");
    Matrix result(m, other.n);

    for (size_t i=0; i<m; i++){
        for (size_t j=0; j<other.n; j++){
            for (size_t k=0; k<n; k++){
                result.matrix[i][j] += matrix[i][k] * other.matrix[k][j];
            }
        }
    }

    return result;
}

Matrix Matrix::operator*(double d){
    Matrix result(m, n);

    for (size_t i=0; i<m; i++){
        for (size_t j=0; j<n; j++){
            result[i][j] = d * matrix[i][j];
        }
    }
    return result;
}

Matrix Matrix::operator^(int k){
    assertm(k > 0, "Expect  non-negative power");
    assertm(m == n, "Matrix must be square");

    if(k == 1){
        return *this;
    }

    Matrix result = (*this) ^ (k/2);
    if (k % 2 == 0){
        return result * result;
    }
    else {
        return result * result * (*this);
    }
}

Matrix Matrix::operator+(Matrix other){
    assertm(m == other.m && n == other.n, "shapes mismatch.");
    Matrix result(m, n);

    for (size_t i=0; i<m; i++){
        for (size_t j=0; j<n; j++){
            result[i][j] = matrix[i][j] + other[i][j];
        }
    }
    return result;
}

Matrix Matrix::operator-(Matrix other){
    assertm(m == other.m && n == other.n, "shapes mismatch.");
    Matrix result(m, n);

    for (size_t i=0; i<m; i++){
        for (size_t j=0; j<n; j++){
            result[i][j] = matrix[i][j] - other[i][j];
        }
    }
    return result;
}

Matrix Matrix::operator-=(Matrix other){
    assertm(m == other.m && n == other.n, "shapes mismatch.");
    for (size_t i=0; i<m; i++){
        for (size_t j=0; j<n; j++){
            matrix[i][j] -= other[i][j];
        }
    }
    return *this;
}

Matrix Matrix::operator-(){
    Matrix result(m, n);

    for (size_t i=0; i<m; i++){
        for (size_t j=0; j<n; j++){
            result[i][j] = -matrix[i][j];
        }
    }
    return result;
}

Matrix Matrix::transpose(){
    Matrix result(n, m);
    for (size_t i=0; i<m; i++){
        for (size_t j=0; j<n; j++){
            result.matrix[j][i] = matrix[i][j];
        }
    }

    result.set_flags(upper, lower, diag, square);
    return result;
}

Matrix Matrix::get_upper(){
    assertm(square, "Not square.");
    Matrix result(n, m);
    for (size_t i=0; i<m; i++){
        for (size_t j=i; j<n; j++){
            result.matrix[i][j] = matrix[i][j];
        }
    }

    result.set_flags(true, lower, lower, square);
    return result;
}

Matrix Matrix::get_lower(){
    assertm(square, "Not square.");
    Matrix result(n, m);
    for (size_t i=0; i<m; i++){
        for (size_t j=0; j<=i; j++){
            result.matrix[i][j] = matrix[i][j];
        }
    }

    result.set_flags(upper, true, upper, square);
    return result;
}


Matrix Matrix::get_upper_unit_diag(){
    assertm(square, "Not square.");
    Matrix result(n, m);
    for (size_t i=0; i<m; i++){
        result.matrix[i][i] = 1.0;
        for (size_t j=i+1; j<n; j++){
            result.matrix[i][j] = matrix[i][j];
        }
    }

    result.set_flags(true, lower, lower, square);
    return result;
}

Matrix Matrix::get_lower_unit_diag(){
    assertm(square, "Not square.");
    Matrix result(n, m);
    for (size_t i=0; i<m; i++){
        result.matrix[i][i] = 1.0;
        for (size_t j=0; j<i; j++){
            result.matrix[i][j] = matrix[i][j];
        }
    }

    result.set_flags(upper, true, upper, square);
    return result;
}

Matrix Matrix::get_diag(){
    assertm(square, "Not square.");
    Matrix result(n, m);
    for (size_t i=0; i<m; i++){
        result.matrix[i][i] = matrix[i][i];
    }

    result.set_flags(true, true, true, true);
    return result;
}

Matrix Matrix::get_diag_inv(){
    assertm(square, "Not square.");
    Matrix result(n, m);
    for (size_t i=0; i<m; i++){
        if (matrix[i][i] == 0){
            //error
        }
        result.matrix[i][i] = 1/matrix[i][i];
    }

    result.set_flags(true, true, true, true);
    return result;
}

void Matrix::exchange_rows(int i, int j){
    assertm(i >= 0 && i < m, "index out of bounds");
    assertm(j >= 0 && j < m, "index out of bounds");
    if(i == j){return ;}
    double swap;
    for(size_t k = 0; k < n; k++){
        swap = matrix[i][k];
        matrix[i][k] = matrix[j][k];
        matrix[j][k] = swap;
    }
}


Matrix Matrix::cholesky(){
    Matrix result = cholesky_decomposition(*this);
    result.set_flags(false, true, NULL, NULL);
    return result;
}

void Matrix::set_flags(
    bool lower=NULL,
    bool upper=NULL,
    bool diag=NULL,
    bool square=NULL
){
    this->lower = lower;
    this->upper = upper;
    this->diag = diag;
    this->square=square;
}


double* Matrix::operator[](int k){
    assertm(k < m && k >= 0, "Out of bounds");
    return matrix[k];
}

Eye::Eye(int n):Matrix(n, n){
    for (size_t i = 0; i < n; i++){
        matrix[i][i] = 1.0;
    }   

    set_flags(true, true, true, true);
    
}

Vector Vector::operator-=(Vector other){
    assertm(length() == other.length(), "shapes mismatch.");
    for (size_t i=0; i<m; i++){
        set(i, matrix[i][0] - other[i]);
    }
    return *this;
}

Vector Vector::operator*(double d){
    Vector result(length());
    for (size_t i=0; i<m; i++){
        result.set(i, matrix[i][0] * d);
    }
    return result;
}

void set_column_vector(Matrix& M, int col, Vector v){
    assertm(col >= 0 && col < M.cols(), "Out of bounds");
    assertm(v.length() == M.rows(), "dimensions mismatch.");
    for (size_t i=0; i<M.rows(); i++){
        M[i][col] = v[i];
    }
}

void set_row_vector(Matrix& M, int row, Vector v){
    assertm(row >= 0 && row < M.rows(), "Out of bounds");
    assertm(v.length() == M.cols(), "dimensions mismatch.");
    for (size_t i=0; i<M.cols(); i++){
        M[row][i] = v[i];
    }
}

Vector get_column_vector(Matrix& M, int col){
    Vector v(M.rows());
    for (size_t i=0; i<M.rows(); i++){
        v.set(i, M[i][col]);
    }
    return v;
}

Vector get_row_vector(Matrix& M, int row){
    Vector v(M.cols());
    for (size_t i=0; i<M.cols();i++){
        v.set(i, M[row][i]);
    }
    return v;
}

Vector diag(Matrix& M){
    assertm(M.square, "Matrix must be square.");
    Vector v(M.rows());
    for (size_t i=0; i<M.rows(); i++){
        v.set(i, M[i][i]);
    }
    return v;
}


Vector gaussian_elimination_lower(Matrix& A, Vector& b){
    assertm(A.lower, "Matrix must be lower triangular.");
    assertm(A.square, "Must be square matrix");
    assertm(A.rows() == b.length(), "Dimensions do not match.");
    double val = 0;
    double result[A.cols()];
    for (size_t i=0; i<A.rows(); i++){
        val = b[i];
        for (size_t j=0; j < i; j++){
            val -= A[i][j] * result[j];
        }
        if (A[i][i] == 0){
            //Error
        }
        result[i] = val / A[i][i];
    }
    return Vector(A.cols(), result);
}

Vector gaussian_elimination_upper(Matrix& A, Vector& b){
    assertm(A.upper, "Matrix must be upper triangular.");
    assertm(A.square, "Must be square matrix");
    assertm(A.rows() == b.length(), "Dimensions do not match.");
    double val = 0;
    double result[A.cols()];

    for (int i=A.rows()-1; i>=0; i--){
        val = b[i];
        for (size_t j=A.cols()-1; j > i; j--){
            val -= A[i][j] * result[j];
        }
        if (A[i][i] == 0){
            //Error
        }
        result[i] = val / A[i][i];
    }
    return Vector(A.cols(), result);
}


Vector gaussian_elimination_diag(Matrix& A, Vector& b){
    assertm(A.diag, "Matrix must be lower triangular.");
    assertm(A.square, "Must be square matrix");
    assertm(A.rows() == b.length(), "Dimensions do not match.");
    double result[A.cols()];

    for (size_t i=0; i<A.rows(); i++){
        if (A[i][i] == 0){
            //Error
        }
        result[i] = b[i] / A[i][i];
    }
    return Vector(A.cols(), result);
}

Vector gaussian_elimination_proper(Matrix& A, Vector& b){
    assertm(A.square, "Must be square matrix");
    assertm(A.rows() == b.length(), "Dimensions do not match.");

    double mult = 0;
    for (size_t i=0; i<A.rows(); i++){
        if (A[i][i] == 0){
            //error
        }
        for (size_t j=i+1; j < A.rows(); j++){
            mult = A[j][i] / A[i][i];
            A[j][i] = 0.0;
            for (size_t k = i+1; k < A.cols(); k++){
                A[j][k] -= mult * A[i][k];
            }
            b.set(j, b[j] - mult * b[i]);
            A[j][i] = mult;
        }
    }

    A.upper = true;
    return gaussian_elimination_upper(A, b);
}


Vector gaussian_elimination(Matrix A, Vector b){
    if (A.diag){
        return gaussian_elimination_diag(A, b);
    } else if (A.lower){
        return gaussian_elimination_lower(A, b);
    } else if (A.upper) {
        return gaussian_elimination_upper(A, b);
    } 
    return gaussian_elimination_proper(A, b);
}

Gauss gaussian_elimination(Matrix A){
    assertm(A.square, "Not a square matrix.");
    bool singular = false;
    int n = A.rows();
    int* perm = new int[n];

    auto colmax = [&A, n](int k){
        double max = std::abs(A[k][k]);
        int argmax = k;
        for (size_t j = k+1; j<n; j++){
            if (std::abs(A[j][k]) > max){
                max = std::abs(A[j][k]);
                argmax = j;
            }
        }
        return argmax;
    };

    for (size_t i=0; i<n-1; i++){
        int amax = colmax(i);
        if(A[amax][i] == 0){
            singular=true;
            perm[i] = 0;
        } else {
            perm[i] = amax;
            A.exchange_rows(i, amax);
            
            //store multipliers
            for (size_t j=i+1; j < n; j++){
                A[j][i] = A[j][i] / A[i][i];
            }
            
            //reduce rows
            for (size_t j=i+1; j < n; j++){
                for (size_t k = i+1; k < n; k++){
                    A[j][k] -= A[j][i] * A[i][k];
                }
            }
        }

    }

    if (A[n-1][n-1] == 0){
        singular = true;
        perm[n-1] = 0;
    } else {
        perm[n-1] = n-1;
    }

    return {
        A, 
        perm, 
        singular
    };
}

Vector gaussian_elimination(Gauss g, Vector b){
    int n = g.A.rows();
    double swap;

    for (size_t i = 0; i < n-1; i++){
        int m = g.perm[i];
        swap = b[i];
        b.set(i, b[m]);
        b.set(m, swap);
    }
        
    for (size_t j=0; j < n-1; j++){
        for (size_t k=j+1; k<n; k++){
            b.set(k, b[k] - g.A[k][j] * b[j]);
        }
    }
    
    bool singular = false;
    for (int i = n-1; i >= 0; i--){
        if (g.A[i][i] == 0){
            singular = true;
            return b;
        }

        b.set(i, b[i] / g.A[i][i]);
        for (size_t j = 0; j < i; j++){
            b.set(j, b[j] - g.A[j][i]* b[i]);
        }
    }

    return b;
}

Matrix gaussian_inverse(Matrix A){
    assertm(A.square, "Must be square matrix");
    int n = A.rows();

    Gauss g = gaussian_elimination(A);
    if(g.singular){
        //error
    }

    Matrix result(n, n);
    for (size_t i = 0; i<n; i++){
        Vector x = gaussian_elimination(g, UnitVec(n, i));
        set_column_vector(result, i, x);
    }
    return result;

}

Matrix cholesky_decomposition(Matrix A){
    assertm(A.square, "Must be square matrix");
    for (size_t i = 0; i < A.rows(); i++){
        for (size_t k = 0; k < i; k++){
            A[i][i] -= A[k][i] * A[k][i];
        }
        if (A[i][i] < 0){
            //Error
        }
        A[i][i] = std::sqrt(A[i][i]);
        for (size_t j = 0; j < i; j++){
            A[i][j] = 0;
        }

        for (size_t j = i+1; j < A.cols(); j++){
            for (size_t k=0; k < i; k++){
                A[i][j] -= A[k][i] * A[k][j];
            }
            A[i][j] = A[i][j] / A[i][i];
        }
    }

    return A;
}

LU LU_decomposition(Matrix A){
    assertm(A.square, "Must be a square matrix.");
    UVec u(A.rows());

    gaussian_elimination_proper(A, u);

    return {
        A.get_lower_unit_diag(),
        A.get_upper()
    };
}

LDV LDV_decomposition(Matrix A){
    LU lu = LU_decomposition(A);

    return {
        lu.L, 
        lu.U.get_diag(), 
        lu.U.get_diag_inv() * lu.U
    };

}


QR QR_decomposition(Matrix A){
    //gram-schmidt for square nonsingular matrices
    assertm(A.square, "Must be a square matrix.");
    int n = A.cols();
    Matrix Q(n, n), R(n, n);

    auto proj = [](Vector v, Vector w){
        return (w.inner_product(v) / w.inner_product(w));
    };

    for (size_t i=0; i<n; i++){
        Vector v = get_column_vector(A, i);
        for (size_t j=0; j < i; j++){
            Vector w = get_column_vector(Q, j);
            R[j][i] = proj(v, w);
            v -= w * R[j][i];
        }
        set_column_vector(Q, i, v * (1 / v.norm()));
        R[i][i] = v.norm();
    }

    return {Q, R};
}

