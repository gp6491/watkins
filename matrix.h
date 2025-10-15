#include<iostream>
#include<iomanip>
#include<ios>
#include<cassert>
#include<array>
#include<cmath>

#define assertm(exp, msg) assert((void(msg), exp))
#define PRECISION 4


class Matrix {
    protected:
        int m{0}, n{0};
        double** matrix;
    
    public:
        int lower{NULL}, upper{NULL}, diag{NULL}, square{NULL}, posdef{NULL};

        Matrix() = default;
        Matrix(int m, int n);
        Matrix(int m, int n, double mat[]);
        virtual ~Matrix(){
            delete matrix;
            matrix = nullptr;
        }
        Matrix(const Matrix& m);

        void print() const;
        void print(std::ostream&) const;
        friend std::ostream& operator<<(std::ostream& out, Matrix& m){
            m.print(out);
            return out;
        }

        void copy(Matrix other);
        void exchange_rows(int i, int j);
        
        Matrix operator*(Matrix other);
        Matrix operator*(double d);
        Matrix operator^(int k);
        Matrix operator+(Matrix other);
        Matrix operator-();
        Matrix operator-(Matrix other);
        Matrix operator-=(Matrix other);

        Matrix transpose();

        Matrix cholesky();
        
        Matrix get_upper();
        Matrix get_lower();

        Matrix get_diag();
        Matrix get_diag_inv();

        Matrix get_upper_unit_diag();
        Matrix get_lower_unit_diag();

        double* operator[](int k);

        int rows() const {return m;}
        int cols() const {return n;}

        protected:
            virtual void set_flags(
                bool lower,
                bool upper,
                bool diag, 
                bool square
            ) final;
};


class Eye : public Matrix {
    public:
        Eye() = default;
        Eye(int n);
        ~Eye() = default;

};

class Vector: public Matrix {
    public: 
        Vector() = default;
        Vector(int n): Matrix(n, 1){}
        Vector(int n, double mat[]): Matrix(n, 1, mat){}
        ~Vector() = default;

        double operator[](int k){
            assertm(k >=0 && k < m, "Out of bounds.");
            return matrix[k][0];
        }

        Vector operator-=(Vector other);
        Vector operator*(double d);

        void set(int k, double d){
            assertm(k >=0 && k < m, "Out of bounds.");
            matrix[k][0] = d;
        }

        int length() const {
            return rows();
        }

        double inner_product(Vector v){
            assertm(length() == v.length(), "dimension mismatch.");
            double sum = 0;
            for (size_t i=0; i<length(); i++){
                sum += v[i] * matrix[i][0];
            }
            return sum;
        }

        double norm(){
            return std::sqrt(inner_product(*this));
        }
};

class UVec: public Vector {
    public:
        UVec() = default;
        UVec(int n): Vector(n){
            for (size_t k=0; k < n; k++){
                matrix[k][0] = 1;
            }
        }
        ~UVec() = default;
};

class UnitVec: public Vector {
    public: 
        UnitVec() = default;
        UnitVec(int n, int k): Vector(n){
            assertm(k >= 0 && k < n, "Out of bounds");
            matrix[k][0] = 1;
        }
        ~UnitVec() = default;

};

void set_column_vector(Matrix& M, int col, Vector v);
void set_row_vector(Matrix& M, int row, Vector v);
Vector get_column_vector(Matrix& M, int col);
Vector get_row_vector(Matrix& M, int row);
Vector diag(Matrix& M);

// Gaussian elimination
struct Gauss{
    Matrix A;
    int* perm;
    bool singular;
};
Gauss gaussian_elimination(Matrix A);
Vector gaussian_elimination(Gauss g, Vector b);
Vector gaussian_elimination(Matrix A, Vector b);
Matrix gaussian_inverse(Matrix A);


Matrix cholesky_decomposition(Matrix A);

struct LU{
    Matrix L, U;
};
LU LU_decomposition(Matrix A);

struct LDV{
    Matrix L, D, V;
};

LDV LDV_decomposition(Matrix A);


struct QR{
    Matrix Q, R;
};
QR QR_decomposition(Matrix A);



