// Reconstruct two of the stress draws, avoiding overlaps entirely for the dynamics.
#include <cstdint>
#include <random>
#include <iostream>
#include <vector>
#include <cstdlib>
using namespace std;
mt19937_64 rng(32149056);
void verify(bool x){if(!x)abort();}
void process(int n,int k,int d,int reps,int index=-1){
    int m=k+1;
    uniform_int_distribution<int> coin(0,99999);
    for(int u=0;u<reps;u++){
        if(u!=index){
            rng.discard(((size_t)n*m+63)/64);
            for(int i=0;i<n;i++)coin(rng);
            continue;
        }
        vector<int8_t> x(n*m);
        for(int l=0;l<n*m;l+=64){
            auto word=rng();
            for(int j=l;j<min(n*m,l+64);j++){
                x[j]=j%m && (word&1)?-1:1;
                word>>=1;
            }
        }
        vector<int> s(n),y(n),W(n*n);
        int bad=0;
        for(int &spin:s){
            spin=coin(rng)<d?-1:1;
            bad+=spin<0;
        }
        for(int i=0;i<n;i++)for(int j=0;j<i;j++){
            int z=0;
            for(int b=0;b<m;b++)z+=x[i*m+b]*x[j*m+b];
            W[i*n+j]=W[j*n+i]=z;
        }
        auto field=[&](int i){
            int z=0;
            for(int j=0;j<n;j++)z+=W[n*i+j]*s[j];
            return z;
        };
        auto score=[&]{
            long long val=n;
            for(int j=0;j<n;j++)val+=s[j]*field(j);
            return val;
        };
        int steps=n==1000?4:5;
        cout<<n<<' '<<k<<" trial "<<index<<" counts "<<bad;
        for(int t=0;t<steps;t++){
            bad=0;
            for(int i=0;i<n;i++){
                int f=field(i);
                y[i]=f==0?s[i]:(f>0?1:-1);
                bad+=y[i]<0;
            }
            s.swap(y);cout<<' '<<bad;
        }
        long long val=score();
        cout<<" scaled score "<<val<<endl;
        verify((n==1000 && bad==3 && val==989272)||(n==12000 && bad==174 && val==146720908));
        int peak=bad;
        for(int t=1;t<=8;t++){
            for(int order:{1,-1})for(int i=0;i<n;i++){
                if(s[i]!=order) continue;
                int f=field(i);
                if(f*s[i]<0){
                    val-=4LL*f*s[i];
                    bad+=s[i];s[i]*=-1;
                    peak=max(peak,bad);
                    if(bad*1000==23*n)cout<<"shell reached round "<<t<<" site "<<i<<" bad "<<bad<<" score numerator "<<val<<endl;
                }
            }
            verify(score()==val);
        }
        cout<<"peak "<<peak<<" after eight "<<bad<<endl;
        verify(n==1000 ? (peak==49 && bad==48) : (peak==310 && bad==307));
    }
}
int main(){
    process(128,15,30000,12);
    for(int n:{1000,4000,12000}){
        int reps=n==1000?300:(n==4000?144:64);
        process(n,n/20,38000,reps);
        process(n,n/20,39000,reps);
        process(n,n/10,26000,reps);
        process(n,n*12/100,15000,reps);
        process(n,n*12/100,18000,reps);
        process(n,n*136/1000,5000,reps,n==1000?265:-1);
        process(n,(n*273+1000)/2000,3500,reps,n==12000?20:-1);
    }
    cout<<"PASS"<<endl;
}
