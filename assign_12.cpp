#include <bits/stdc++.h>
using namespace std;
vector<vector<double>> A,B1_inv;
vector<double> B,obj,delta,Xk,XB;
vector<int> typ;
vector<int> un_restricted;
vector<int> slack,surplus,artificial;
vector<int> additional;
int cnt=0;
vector<int> basic;
double answer;
int n,m;
string s;
int iteration;
int enter,leave;

void input();
void step1_change_to_std_from();
void step2_construct();
void step3_compute_delta();
bool step4_test_for_optimality();
void step5_determine_enterring_vector();
void step6_compute_Xk();
void step7_determine_leaving_vector();
void step8_determination_of_improved_soln();
void simulate();

void display(){
    cout<<"DETAILS FOR ITERATION :"<<iteration<<endl;
    cout<<"ENTERRING VARIABLE: "<<enter<<endl;
    cout<<"LEAVING VARIABLE: "<<leave<<endl;
    cout<<"DELTA: ";
    for(int i=0;i<n;i++){
        cout<<delta[i]<<setw(10);
    }
    cout<<endl;
    cout<<endl;
    cout<<"MAIN TABLE:" <<endl;
    cout<<"Basis"<<setw(20)<<"INVERSE OF B1"<<setw(11+(m-4)*3)<<"XB"<<setw(10)<<"Xk"<<endl;
    for(int i=0;i<m;i++){
        cout<<"a"<<basic[i]<<setw(12);
        for(int j=0;j<m;j++){
            cout<<B1_inv[i][j]<<setw(6);
        }
        cout<<setw(10);
        cout<<XB[i]<<setw(10)<<Xk[i]<<endl;
    }
    cout<<endl;
    cout<<"ADDITIONAL TABLE:"<<endl;
    cout<<setw(8);
    for(auto x:additional){
        cout<<"a"<<x<<setw(10);
    }
    cout<<endl;
    for(int i=0;i<m;i++){
        for(auto x:additional){
            cout<<A[i][x]<<setw(10);
        }
        cout<<endl;
    }
    cout<<endl;
    cout<<endl;
}

void simulate(){
    iteration++;
    if(iteration>1)
    display();
    step3_compute_delta();
    bool flag=step4_test_for_optimality();
    if(flag==false){
        cout<<"ANSWER IS: "<<XB[0]<<endl;
        return;
    }
    step5_determine_enterring_vector();
    step6_compute_Xk();
    step7_determine_leaving_vector();
    step8_determination_of_improved_soln();
    simulate();
}

void step8_determination_of_improved_soln(){
    for(auto &x:additional){
        if(x==enter){
            x=basic[leave];
            break;
        }
    }
    basic[leave]=enter;
    double ratio=Xk[leave];
    for(int i=0;i<m;i++){
        B1_inv[leave][i]=B1_inv[leave][i]/ratio;
    }
    Xk[leave]=1;
    XB[leave]=XB[leave]/ratio;

    for(int i=0;i<m;i++){
        if(i!=leave){
            XB[i]=XB[i]-XB[leave]*Xk[i];
            for(int j=0;j<m;j++){
                B1_inv[i][j]=B1_inv[i][j]-B1_inv[leave][j]*Xk[i];
            }
            Xk[i]=0;
        }
    }
}

void step7_determine_leaving_vector(){
    int mn=INT32_MAX;
    for(int i=0;i<m;i++){
        if(Xk[i]>0){
            double val=XB[i]/Xk[i];
            if(val<mn){
                mn=val;
                leave=i;
            }
        }
    }
}

void step6_compute_Xk(){
    Xk.resize(m);
    for(int i=0;i<m;i++){
        double val=0;
        for(int j=0;j<m;j++){
            val=val+B1_inv[i][j]*A[j][enter];
        }
        Xk[i]=val;
    }
}

void step5_determine_enterring_vector(){
    double mn=0;
    for(int i=0;i<n;i++){
        if(delta[i]<mn){
            mn=delta[i];
            enter=i;
        }
    }
}

bool step4_test_for_optimality(){
    for(int i=0;i<n;i++){
        if(delta[i]<0){
            return true;
        }
    }
    return false;
}

void step3_compute_delta(){
    for(int i=0;i<n;i++){
        double val=0;
        for(int j=0;j<m;j++){
            val=val+A[j][i]*B1_inv[0][j];
        }
        delta[i]=val;
    }
}

void step2_construct(){
    B1_inv.assign(m,vector<double>(m,0));
    XB.resize(n);
    for(int i=0;i<m;i++){
        B1_inv[i][i]=1;
        XB[i]=B[i];
    }
    delta.resize(n);
}

void step1_change_to_std_form(){
    vector<vector<double>> temp_A(m+1,vector<double>(n+m+1,0));
    vector<double> temp_B(m+1,0);
    for(int i=0;i<m;i++){
        for(int j=0;j<n;j++){
            temp_A[i+1][j+1]=A[i][j];
        }
    }
    for(int i=1;i<=m;i++){
        temp_A[i][i+n]=1;
    }
    temp_A[0][0]=1;
    for(int i=0;i<n;i++){
        temp_A[0][i+1]=obj[i]*-1;
    }
    basic.push_back(0);
    for(int i=0;i<m;i++){
        temp_B[i+1]=B[i];
    }
    for(int i=n+1;i<=n+m;i++){
        basic.push_back(i);
    }
    for(int i=1;i<=n;i++){
        additional.push_back(i);
    }
    n=n+m+1;
    m=m+1;
    A=temp_A;
    B=temp_B;
}

void input(){
    cout<<"ENTER THE NUMBER OF VARIABLES: ";
    cin>>n;

    cout<<"ENTER THE NUMBER OF EQUATIONS: ";
    cin>>m;

    cnt=0;
    A.resize(m,vector<double>(n));
    B.resize(m);
    typ.resize(m);
    obj.resize(n);
    un_restricted.resize(n);
    slack.clear();
    surplus.clear();
    artificial.clear();

    for(int i=0;i<n;i++){
        cout<<"IS VARIABLE "<<i+1<<" RESTRICTED? (Y/N) ";
        char ch;
        cin>>ch;
        if(ch=='N'){
            un_restricted[i]=true;
            cnt++;
        }
    }

    cout<<"ENTER THE EQUATIONS: "<<endl;
    for(int i=0;i<m;i++){
        cout<<"ENTER THE TYPE: (=/>/<) ";
        char ch;
        cin>>ch;

        if(ch=='='){
            typ[i]=0;
        }
        else if(ch=='<'){
            typ[i]=1;
        }
        else{
            typ[i]=2;
        }

        cout<<"ENTER THE LEFT HAND SIDE OF THE EQUATION: ";
        for(int j=0;j<n;j++){
            cin>>A[i][j];
        }

        cout<<"ENTER THE RIGHT HAND SIDE OF THE EQUATION: ";
        cin>>B[i];
    }

    cout<<"ENTER THE COEFFICIENTS OF THE OBJECTIVE FUNCTION: ";
    for(int i=0;i<n;i++){
        cin>>obj[i];
    }

    cout<<"MAXIMISE / MINIMISE? ";
    cin>>s;
}

int main(){
    additional.clear();
    cout<<fixed<<setprecision(2);
    input();
    step1_change_to_std_form();
    step2_construct();
    simulate();
}