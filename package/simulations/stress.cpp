// Single-threaded simulation in target gauge. Integer overlaps include target at j=0.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
mt19937_64 gen(32149056);
void require(bool x){if(!x) abort();}
void experiment(int N,int K,int rate,int steps,int shell,int reps){
    const int m=K+1;
    vector<int8_t> mat((size_t)N*m);
    vector<int> state(N),after(N),u(m);
    for(int trial=0;trial<reps;trial++){
        uniform_int_distribution<int> toss(0,99999);
        for(size_t k=0;k<mat.size();){
            auto w=gen();
            for(int b=0;b<64 && k<mat.size();b++,k++,w>>=1)
                mat[k]=(w&1)?-1:1;
        }
        for(int i=0;i<N;i++){
            mat[(size_t)i*m]=1;
            state[i]=toss(gen)<rate?-1:1;
        }
        auto rebuild=[&]{
            fill(u.begin(),u.end(),0);
            for(int i=0;i<N;i++){
                auto *x=mat.data()+(size_t)i*m;
                int v=state[i];
                for(int j=0;j<m;j++)u[j]+=v*x[j];
            }
        };
        auto field=[&](int i){
            int sum= -m*state[i];
            auto *x=mat.data()+(size_t)i*m;
            for(int j=0;j<m;j++)sum+=x[j]*u[j];
            if(N<300){
                int literal=0;
                for(int l=0;l<N;l++) if(l!=i)
                    for(int j=0;j<m;j++)literal+=x[j]*mat[(size_t)l*m+j]*state[l];
                require(sum==literal);
            }
            return sum;
        };
        auto square=[&]{long long q=0;for(int x:u)q+=(long long)x*x;return q;};
        int ties=0;
        rebuild();
        cout<<N<<' '<<K<<' '<<rate<<' '<<steps<<' '<<shell<<' '<<trial<<' '<<(N-u[0])/2;
        for(int t=1;t<=steps;t++){
            for(int i=0;i<N;i++){
                int f=field(i);
                if(!f)ties++;
                after[i]=f? (f<0?-1:1):state[i];
            }
            after.swap(state);
            rebuild();
            cout<<' '<<(N-u[0])/2;
        }
        const long long q0=square();
        int peak=(N-u[0])/2;
        int changes=0,round=0;
        long long gain=0;
        // In each round, visit current correct sites first, then current wrong sites.
        // Newly damaged sites may thus be visited twice. Stop early on a full quiet round.
        for(;round<8;round++){
            int old=changes;
            for(int side:{1,-1}) for(int i=0;i<N;i++)if(state[i]==side){
                int f=field(i);
                if(!f)ties++;
                if(f*side<0){
                    gain-=4LL*f*side;
                    auto *x=mat.data()+(size_t)i*m;
                    for(int j=0;j<m;j++)u[j]-=2*side*x[j];
                    state[i]=-side;
                    changes++;
                    peak=max(peak,(N-u[0])/2);
                }
            }
            if(changes==old) break;
        }
        vector<int> last=u;
        rebuild();
        require(last==u && square()-q0==gain);
        cout<<' '<<q0<<' '<<peak<<' '<<(N-u[0])/2<<' '<<round<<' '<<changes<<' '<<ties<<'\n';
    }
    cout<<flush;
}
int main(int argc, char **argv){
    if(argc>1){
        gen.seed(95027913);
        experiment(64000,3200,39000,5,30,64);
        experiment(40000,5460,3500,5,23,48);
        return 0;
    }
    experiment(128,15,30000,5,30,12);
    for(int n:{1000,4000,12000}){
        int reps=n==1000?300:(n==4000?144:64);
        experiment(n,n/20,38000,4,30,reps);
        experiment(n,n/20,39000,5,30,reps);
        experiment(n,n/10,26000,4,30,reps);
        experiment(n,n*12/100,15000,3,30,reps);
        experiment(n,n*12/100,18000,3,30,reps);
        experiment(n,n*136/1000,5000,4,23,reps);
        experiment(n,(n*273+1000)/2000,3500,5,23,reps);
    }
    experiment(32000,1600,39000,5,30,48);
    experiment(24000,3276,3500,5,23,36);
}
