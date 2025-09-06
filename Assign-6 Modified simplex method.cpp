#include <iostream>
#include <vector>
#include <algorithm>
#include <cmath>
#include <set>
#include <string>
#include <limits>
#include <climits>
#include <fstream>
using namespace std;

// todo
//--> slack variables

// std::ifstream cin("cin.txt");

void takeIntcin(int &x, string s = "")
{
    if (s != "")
    {
        cout << s << endl;
    }
    cin >> x;
}

// for 1-D matrix
void takeMatrixcin(const int matrixSize, vector<double> &matrix, string s = "")
{
    if (s != "")
    {
        cout << s << endl;
    }
    for (int i = 0; i < matrixSize; i++)
    {
        int x;
        cin >> x;
        matrix.push_back(x);
    }
}
// for square 2-D matrix
void takeMatrixcin(const int matrixSize, vector<vector<double>> &matrix, string s = "")
{
    if (s != "")
    {
        cout << s << endl;
    }
    for (int i = 0; i < matrixSize; i++)
    {
        matrix.push_back({});
        for (int j = 0; j < matrixSize; j++)
        {
            int x;
            cin >> x;
            matrix[i].push_back(x);
        }
    }
}
// for rectangle 2-D matrix
void takeMatrixcin(const int numRows, const int numCols, vector<vector<double>> &matrix, string s = "")
{
    if (s != "")
    {
        cout << s << endl;
    }
    for (int i = 0; i < numRows; i++)
    {
        matrix.push_back({});
        for (int j = 0; j < numCols; j++)
        {
            int x;
            cin >> x;
            matrix[i].push_back(x);
        }
    }
}

void printMatrix(const vector<double> &matrix, string s = "")
{
    if (s != "")
    {
        cout << s << endl;
    }
    int matrixSize = matrix.size();
    for (int i = 0; i < matrixSize; i++)
    {
        cout << matrix[i] << "\t";
    }
    cout << endl;
}

void printMatrix(const vector<vector<double>> &matrix, string s = "")
{
    if (s != "")
    {
        cout << s << endl;
    }
    for (int i = 0; i < matrix.size(); i++)
    {
        for (int j = 0; j < matrix[i].size(); j++)
        {
            cout << matrix[i][j] << "\t";
        }
        cout << endl;
    }
}

vector<vector<double>> multiplyVector(vector<vector<double>> &A, vector<vector<double>> &B)
{
    int m1 = A.size(), n1 = A[0].size(), n2 = B[0].size();
    vector<vector<double>> result(m1, vector<double>(n2, 0));
    for (int i = 0; i < m1; i++)
    {
        for (int j = 0; j < n2; j++)
        {
            for (int k = 0; k < n1; k++)
            {
                result[i][j] += A[i][k] * B[k][j];
            }
        }
    }
    return result;
}

double multiplyVector(vector<double> &A, vector<double> &B)
{
    double result = 0;
    for (int i = 0; i < A.size(); i++)
    {
        result += A[i] * B[i];
    }
    return result;
}
void printModifiedSimplexTable(int numEquations, int numVariables, vector<double> &C, vector<double> &CB, vector<double> &delta, vector<double> &B, vector<vector<double>> &X, vector<double> &XB, vector<double> &orderedX)
{
    cout << "\t\t* * * Simplex Table * * *" << endl;
    cout << "\t" << "\t";
    for (int i = 0; i < C.size(); i++)
    {
        cout << C[i] << "\t";
    }
    cout << endl;
    cout << "B\t" << "CB\t";
    for (int i = 0; i < numEquations + numVariables; i++)
    {
        cout << "X" << orderedX[i] + 1 << "\t";
    }
    cout << "XB\t" << endl;
    for (int i = 0; i < numEquations; i++)
    {
        cout << "x" << B[i] + 1 << "\t" << CB[i] << " \t";
        for (int j = 0; j < numVariables + numEquations; j++)
        {
            cout << X[j][i] << "\t";
        }
        cout << XB[i] << endl;
    }
    cout << "X*C" << "\t\t";
    for (int i = 0; i < numEquations + numVariables; i++)
    {
        cout << delta[i] << "\t";
    }
    cout << "z = " << multiplyVector(XB, CB) << endl;
}

// 1-based indexing function
vector<double> getColumn(int col, vector<vector<double>> &A)
{
    vector<double> result;
    for (int i = 0; i < A.size(); i++)
        result.push_back(A[i][col]);
    return result;
}

void modifyBasis(vector<double> &B, double toBeRemoved, double toBeInserted, vector<double> &CB, vector<double> &C, vector<double> &orderedX)
{
    CB[toBeRemoved] = C[toBeInserted];
    // B[toBeRemoved] = toBeInserted;

    // for(int i = 0; i < CB.size(); i++){
    //     if(CB[i]==orderedX[toBeRemoved]){
    //         CB[i] = C[orderedX[toBeInserted]];
    //     }
    // }
    for (int i = 0; i < B.size(); i++)
    {
        if (B[i] == orderedX[toBeRemoved])
        {
            B[i] = orderedX[toBeInserted];
        }
    }
}

bool checkNegative(vector<double> &delta)
{
    for (int i = 0; i < delta.size(); i++)
    {
        if (delta[i] < 0)
            return true;
    }
    return false;
}

vector<double> getSolution(vector<double> &B, vector<double> &XB, int numVariables)
{
    vector<double> solution(numVariables, 0);
    for (int i = 0; i < B.size(); i++)
    {
        if (B[i] < numVariables)
        {
            solution[B[i]] = XB[i];
        }
    }
    return solution;
}

double resolveDegeneracy(vector<double> &tieIndexes, vector<vector<double>> &X, double &pivotColumn, vector<double> &delta, vector<double> &B, vector<double> &C, vector<double> &CB, vector<double> &orderedX)
{
    cout << "Resolving" << endl;
    vector<vector<double>> oldX = X;
    vector<double> oldDelta = delta;
    vector<double> oldC = C;
    for (int i = 0; i < B.size(); i++)
    {
        swap(X[i], X[B[i]]);
        swap(delta[i], delta[B[i]]);
        swap(C[i], C[B[i]]);
        swap(orderedX[i], orderedX[B[i]]);
        // B[i] = i;
        CB[i] = C[i];
    }
    double minDelta = INT_MAX;
    for (int i = 0; i < delta.size(); i++)
    {
        if (delta[i] < minDelta)
        {
            minDelta = delta[i];
            pivotColumn = i;
        }
    }
    int ind = 0;
    double pivotRow;
    while (ind < X.size())
    {
        double minRatio = INT_MAX;
        int count;
        for (int i = 0; i < tieIndexes.size(); i++)
        {
            if (X[ind][tieIndexes[i]] / X[pivotColumn][tieIndexes[i]] <= minRatio)
            {
                if (X[ind][tieIndexes[i]] / X[pivotColumn][tieIndexes[i]] == minRatio)
                {
                    count++;
                }
                else
                {
                    count = 1;
                }
                minRatio = X[ind][tieIndexes[i]] / X[pivotColumn][tieIndexes[i]];
                pivotRow = tieIndexes[i];
            }
        }
        ind++;
        if (count > 1)
            continue;
        return pivotRow;
    }
    return pivotRow;
}

void modifiedSimplexMethod()
{

    int numVariables, numEquations, minimiseFlag = 0;
    takeIntcin(numEquations, "Enter number of equations:");
    takeIntcin(numVariables, "Enter number of variables:");

    vector<vector<double>> A;
    vector<double> b, expression, sign;
    takeMatrixcin(numVariables, expression, "Enter the objective expression:");

    takeIntcin(minimiseFlag, "Maximise(0)/Minimise(1)");
    if (minimiseFlag)
    {
        for (int i = 0; i < expression.size(); i++)
            expression[i] *= -1;
    }

    takeMatrixcin(numEquations, numVariables, A, "Enter matrix A:");
    takeMatrixcin(numEquations, sign, "-1: <=   0: =   1: >= :");
    takeMatrixcin(numEquations, b, "Enter matrix b:");

    // make b[i]s positive
    for (int i = 0; i < b.size(); i++)
    {
        if (b[i] < 0)
        {
            b[i] *= -1;
            for (auto x : A[i])
                x *= -1;
            sign[i] *= -1;
        }
    }

    cout << "Restricted(0)/Unrestricted(1)" << endl;
    for (int i = 0; i < numVariables; i++)
    {
        int choice;
        takeIntcin(choice, "x" + (i + 1));
        if (choice == 1)
        {
            for (int j = 0; j < numEquations; j++)
                A[j].push_back(-1 * A[j][i]);
        }
    }

    vector<double> surplus, slack, artificial;
    vector<double> B;  // list of indexes of basic variables
    vector<double> NB; // list of indexes of nonbasic variables

    for (int i = 0; i < numVariables; i++)
        NB.push_back(i);

    for (int i = 0; i < numEquations; i++)
    {
        if (sign[i] == -1)
        {
            for (int j = 0; j < numEquations; j++)
            {
                if (j != i)
                    A[j].push_back(0);
                else
                    A[j].push_back(1);
            }
            slack.push_back(A[0].size() - 1);
            B.push_back(A[0].size() - 1);
        }
        else if (sign[i] == 1)
        {
            for (int j = 0; j < numEquations; j++)
            {
                if (j != i)
                {
                    A[j].push_back(0);
                    A[j].push_back(0);
                }
                else
                {
                    A[j].push_back(-1);
                    A[j].push_back(1);
                }
            }
            surplus.push_back(A[0].size() - 2);
            artificial.push_back(A[0].size() - 1);
            B.push_back(A[0].size() - 1);
        }
        else
        {
            for (int j = 0; j < numEquations; j++)
            {
                if (j != i)
                    A[j].push_back(0);
                else
                    A[j].push_back(1);
            }
            artificial.push_back(A[0].size() - 1);
            B.push_back(A[0].size() - 1);
        }
    }
    // vector<vector<int>> a(n, vector<int>(n))

    vector<double> XB = b; // values of basic variables
    vector<double> CB(numEquations, 0);
    vector<double> C = expression;
    vector<double> orderedX;

    for (int i = numVariables; i < numEquations + numVariables; i++)
    {
        C.push_back(0);
    }
    for (int i = 0; i < numEquations + numVariables; i++)
        orderedX.push_back(i);

    vector<vector<double>> X; // collection of columns of A
    for (int i = 0; i < numEquations + numVariables; i++)
        X.push_back(getColumn(i, A));

    vector<double> delta(numEquations + numVariables);

    for (int i = 0; i < numEquations + numVariables; i++)
        delta[i] = multiplyVector(CB, X[i]) - C[i];

    int cnt = 0;
    int iter = 10;
    do
    {
        printModifiedSimplexTable(numEquations, numVariables, C, CB, delta, B, X, XB, orderedX);
        printMatrix(getSolution(B, XB, numVariables), "Solution:");
        // get pivotColumn
        double minDelta = INT_MAX, pivotColumn;
        for (int i = 0; i < delta.size(); i++)
        {
            if (delta[i] < minDelta)
            {
                minDelta = delta[i];
                pivotColumn = i;
            }
        }

        // get pivotRow
        double pivotRow, minimumRatio = INT_MAX;
        vector<double> tieIndexes;
        for (int i = 0; i < XB.size(); i++)
        {
            if ((X[pivotColumn][i] > 0 && XB[i] >= 0) || (X[pivotColumn][i] < 0 && XB[i] < 0))
            {
                if (XB[i] / X[pivotColumn][i] <= minimumRatio)
                {
                    if (XB[i] / X[pivotColumn][i] == minimumRatio)
                    {
                        tieIndexes.push_back(i);
                    }
                    else
                    {
                        tieIndexes.clear();
                        tieIndexes.push_back(i);
                    }
                    minimumRatio = XB[i] / X[pivotColumn][i];
                    pivotRow = i;
                }
            }
            if (minimumRatio == INT_MAX)
            {
                cout << "Unbounded solution" << endl;
                return;
            }
        }

        if (tieIndexes.size() > 1)
        {
            cout << "Degeneracy exists" << endl;
            return;

            pivotRow = resolveDegeneracy(tieIndexes, X, pivotColumn, delta, B, C, CB, orderedX);
            printModifiedSimplexTable(numEquations, numVariables, C, CB, delta, B, X, XB, orderedX);
            printMatrix(getSolution(B, XB, numVariables), "Solution:");
        }

        double pivotElement = X[pivotColumn][pivotRow];

        vector<vector<double>> oldX = X;

        for (int col = 0; col < X.size(); col++)
        {
            for (int row = 0; row < X[0].size(); row++)
            {
                if (row == pivotRow)
                    X[col][row] = oldX[col][row] / pivotElement;
                else
                    X[col][row] = oldX[col][row] - (oldX[col][pivotRow] / (double)pivotElement) * oldX[pivotColumn][row];
            }
        }

        vector<double> oldXB = XB;
        for (int i = 0; i < XB.size(); i++)
        {
            if (i == pivotRow)
                XB[i] = oldXB[i] / pivotElement;
            else
                XB[i] = oldXB[i] - (oldXB[pivotRow] / pivotElement) * oldX[pivotColumn][i];
        }

        modifyBasis(B, pivotRow, pivotColumn, CB, C, orderedX);

        for (int i = 0; i < numEquations + numVariables; i++)
        {
            delta[i] = multiplyVector(CB, X[i]) - C[i]; // can write function for this opearation
        }

        // cnt++;
        // if(cnt==4){
        //     exit(0);

        // }
        iter--;

    } while (checkNegative(delta) && iter);

    // final ressult
    printModifiedSimplexTable(numEquations, numVariables, C, CB, delta, B, X, XB, orderedX);
    printMatrix(getSolution(B, XB, numVariables), "Solution:");

    if (iter == 0)
    {
        cout << "Unbounded" << endl;
    }
}

int main()
{
    modifiedSimplexMethod();
    return 0;
}

/*
2
2
3 9
0
1 4 1 2
-1 -1
8 4
0
0


2 2
2 1
0
1 -1 2 -1
-1 -1
10 40
0 0

1 0 1 0 0
0 2 0 4 0
3 2  0 0 1

*/