#include <iostream>
#include <vector>
#include <cmath>

using namespace std;

void gaussSeidel(const vector<vector<double>> &a, const vector<double> &b, vector<double> &x, int n, int maxItrs, double tolerance)
{
    for (int iter = 0; iter < maxItrs; ++iter)
    {
        vector<double> prev_x = x;

        for (int i = 0; i < n; ++i)
        {
            double sum = b[i];
            for (int j = 0; j < n; ++j)
            {
                if (i != j)
                {
                    sum -= a[i][j] * x[j];
                }
            }
            x[i] = sum / a[i][i];
        }

        double error = 0.0;
        for (int i = 0; i < n; ++i)
        {
            error += fabs(x[i] - prev_x[i]);
        }
        if (error < tolerance)
        {
            cout << "Converged after " << iter + 1 << " iterations." << endl;
            return;
        }
    }
    cout << "Cannot converge in "<< maxItrs  << endl;
}

bool isDiagDominant(vector<vector<double>> &a)
{
    int n = a.size();
    for (int row = 0; row < n; row++)
    {
        int diagEle = 0;
        int otherEle = 0;
        for (int col = 0; col < n; col++)
        {
            if (col == row)
                diagEle = a[row][col];
            else
                otherEle = a[row][col];
        }
        if (otherEle < diagEle)
            return true;
    }
    return false;
}

int main()
{
    int n;
    cout << "Enter the number of equations: ";
    cin >> n;

    vector<vector<double>> a(n, vector<double>(n));
    vector<double> b(n),x(n, 0.0);

    cout << "Enter the coefficients matrix (aij):" << endl;
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            cin >> a[i][j];
        }
    }
    bool isConvrg = isDiagDominant(a);
    if(!isConvrg){
        cout<<"Matrix 'a' is not diagonally dominant."<<endl;
        return 0;
    }
    cout << "Enter the constants vector (bi):" << endl;
    for (int i = 0; i < n; ++i)
    {
        cin >> b[i];
    }

    int maxItrs;
    double tolerance;
    cout << "Enter the maximum number of iterations: ";
    cin >> maxItrs;
    cout << "Enter the tolerance: ";
    cin >> tolerance;

    gaussSeidel(a, b, x, n, maxItrs, tolerance);

    cout << "Solution:" << endl;
    for (int i = 0; i < n; ++i)
    {
        cout << "x" << i + 1 << " = " << x[i] << endl;
    }

    return 0;
}