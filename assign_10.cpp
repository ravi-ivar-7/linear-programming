#include <bits/stdc++.h>
using namespace std;

int maxi = -1;
int piv_col=-1;
int itr = 1;

void maximize(int &mx, vector<double> &coeff) {
    if (mx) return;
    for (auto &x : coeff) x *= -1;
}

vector<double> computeDelta(vector<double> &cb, vector<vector<double>> &A, vector<double> &coeff) {
    vector<double> delta(A[0].size(),0);
    for (int j = 0; j < A[0].size(); j++) {
        double sum = 0;
        for (int i = 0; i < cb.size(); i++) {
            sum += cb[i] * A[i][j];
        }
        delta[j] = sum - coeff[j];
    }
    return delta;
}

void printTable(vector<double> &cb, vector<vector<double>> &A, vector<double> &b, vector<double> &delta, vector<double> &coeff, vector<int> &xb) {
    cout << "\nTable " << itr++ << endl;

    cout << "Basic Variables: ";
    for (auto var : xb) cout << "x" << var << " ";
    cout << "\n";

    cout << "\t\t";
    for (int i = 0; i < coeff.size(); i++) {
        cout << coeff[i] << "\t";
    }
    cout << "\n";

    cout << "XB" << "\t" <<"CB" << "\t" << "b";
    for (int i = 0; i < A[0].size(); i++) {
        cout << "\t" <<"X" << i + 1;
    }
    cout << "\n";

    for (int i = 0; i < A.size(); i++) {
        cout << "x" << xb[i] << "\t";
        if (fabs(cb[i]) < 1e-6) {
            cout << "0";
        } else {
            cout << cb[i];
        }
        if (fabs(b[i]) < 1e-6) {
            cout << "\t" << "0";
        } else {
            cout << "\t" << b[i];
        }
        for (int j = 0; j < A[0].size(); j++) {
            if (fabs(A[i][j]) < 1e-6) {
                cout << "\t" << "0";
            } else {
                cout << "\t" << A[i][j];
            }
        }
        cout << endl;
        
    }
    cout << "\t\t" << "Delta" << "\t";
    for (int i = 0; i < delta.size(); i++) {
        if (fabs(delta[i]) < 1e-6) {
            cout << "0" << "\t";
        } else {
            cout << delta[i] << "\t";
        }
    }
    cout << "\n";
}

int findPivotRow(vector<double> &b) {
    double mn = INT_MAX;
    int piv_row = -1;
    for (int i = 0; i < b.size(); i++) {
        if(mn > b[i]){
            mn = b[i];
            piv_row = i;
        }
    }
    if(mn > 0) return -1;
    return piv_row;
}

int findPivotColumn(vector<vector<double>> &A, int piv_row, vector<double> &delta) {
    int piv_col=-1;
    double feas = min_element(delta.begin(), delta.end()) - delta.begin();
    if(feas < 0) return -1;
    if(piv_row == -1) return -2;
    double mx = INT_MIN;
    for(int i=0;i<A[piv_row].size();i++){
        if(A[piv_row][i]<0){
            if(mx < (delta[i]/A[piv_row][i])){
                mx = (delta[i]/A[piv_row][i]);
                piv_col = i;
            }
        }
    }
    return piv_col;
}

void pivotOperation(vector<vector<double>> &A, vector<double> &b, int piv_row, int piv_col) {
    double piv_val = A[piv_row][piv_col];

    for (int j = 0; j < A[0].size(); j++) {
        A[piv_row][j] /= piv_val;
    }
    b[piv_row] /= piv_val;

    for (int i = 0; i < A.size(); i++) {
        if (i != piv_row) {
            double factor = A[i][piv_col];
            for (int j = 0; j < A[0].size(); j++) {
                A[i][j] -= factor * A[piv_row][j];
            }
            b[i] -= factor * b[piv_row];
        }
    }
}

void updateCBandXB(vector<double> &cb, vector<int> &xb, vector<double> &coeff, int piv_col, int piv_row) {
    cb[piv_row] = coeff[piv_col];
    xb[piv_row] = piv_col + 1;
}

int main(){
    cout << "Enter the type(for maximum type 1, for minimum type 0): ";
    cin >> maxi;

    int var_num;
    cout << "Enter the number of variables: ";
    cin >> var_num;

    vector<double> coeff(var_num);
    cout << "Enter the coefficients of variables: ";
    for (int i = 0; i < var_num; i++) cin >> coeff[i];

    int eqn_num;
    cout << "Enter the number of equations: ";
    cin >> eqn_num;

    vector<vector<double>> A(eqn_num, vector<double>(var_num));
    cout << "Enter the coefficient matrix:\n";
    for (int i = 0; i < eqn_num; i++) {
        for (int j = 0; j < var_num; j++) {
            cin >> A[i][j];
        }
    }
    
    vector<int> sign(eqn_num);
    cout << "Enter the signs - <=/=/>= (-1/0/1): ";
    for (int i = 0; i < eqn_num; i++) cin >> sign[i];

    vector<double> B(eqn_num);
    cout << "Enter the constants: ";
    for (int i = 0; i < eqn_num; i++) cin >> B[i];

    vector<int> res(var_num, 0);
    cout << "Enter the restriction >=0 (If yes then type 1 else if no then type 0): ";
    for (int i = 0; i < var_num; i++) cin >> res[i];

    maximize(maxi, coeff);

    int extra_var = 0;
    for (int i = 0; i < var_num; i++) {
        if (!res[i]) {
            for (int j = 0; j < eqn_num; j++){
                A[j].push_back(-A[j][i]);
            }
            coeff.push_back(-coeff[i]);
            extra_var++;
        }
    }
    var_num += extra_var;

    for (int i = 0; i < eqn_num; i++) {
        if (sign[i] == 1) {
            for (auto &x : A[i]) x *= -1;
            B[i] *= -1;
            sign[i] *= -1;
        }
        else if(sign[i] == 0){
            vector<double> new_row(var_num);
            sign[i] = -1;
            for (int j = 0; j < var_num; j++) {
                new_row[j] = -A[i][j];  
            }
            A.push_back(new_row);
            B.push_back(-B[i]); 
            sign.push_back(-1);
            eqn_num++;
        }
    }

    vector<double> cb(eqn_num, 0);
    vector<int> xb;
    vector<double> b = B;
    int curr = var_num;

    for(int i=0;i<eqn_num;i++){
        curr++;
        xb.push_back(curr);
        coeff.push_back(0);
        A[i].push_back(1);
        for (int j = 0; j < eqn_num; j++) {
            if (j == i) continue;
            A[j].push_back(0);
        }
    }
    vector<double> delta = computeDelta(cb, A, coeff);

    while (true) {
        printTable(cb, A, b, delta, coeff, xb);

        double obj = 0;
        for (int i = 0; i < cb.size(); i++) {
            obj += cb[i] * b[i];
        }
        if(maxi==0) obj *= -1;
        cout<<"Objective Function Value: "<<obj<<"\n";

        int piv_row = findPivotRow(b);
        piv_col = findPivotColumn(A, piv_row,  delta);
        if (piv_col == -1) {
            cout << "Infeasible Solution" << endl;
            break;  
        }
        else if(piv_col == -2) break;
        cout<<"Pivot Column: "<<piv_col+1<<"\n";
        cout<<"Pivot Row: "<<piv_row+1<<"\n";

        pivotOperation(A, b, piv_row, piv_col);
        updateCBandXB(cb, xb, coeff, piv_col, piv_row);
        delta = computeDelta(cb, A, coeff);
    }
    vector<double> result(var_num, 0);
    for (int i = 0; i < eqn_num; i++) {
        if (xb[i] <= var_num) {
            result[xb[i] - 1] = b[i];
        }
    }

    if(piv_col == -2){
        cout << "\nOptimal Solution:\n";
        for (int i = 0; i < var_num; i++) {
            cout << "x" << i + 1 << " = " << result[i] << "\n";
        }

        double optimal_value = 0;
        for (int i = 0; i < cb.size(); i++) {
            optimal_value += cb[i] * b[i];
        }
        if(maxi==0) optimal_value *= -1;

        cout << "Optimal value: " << optimal_value << endl;
    }
}