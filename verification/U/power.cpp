#ifdef NDEBUG
#error Run this verifier with assertions enabled
#endif
// Exact polynomial membership by lifting an integer linear system.
// Compile with a compiler providing unsigned __int128 and 64-bit uint64_t.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <utility>
#include <vector>
#include <unordered_map>
using namespace std;
using U=uint64_t;
using W=unsigned __int128;
constexpr U p=1000003;
constexpr int D=6;
#ifdef SECOND
constexpr int N=8, degree=12, count_m=368, count_r=281, target=4;
#else
constexpr int N=9, degree=17, count_m=2207, count_r=1952, target=5;
#endif
using Digits=array<U,D>;
using Row=vector<U>;
#ifdef SECOND
int weights[N]={1,2,2,2,3,3,4,5};
#else
int weights[N]={1,2,2,2,3,3,4,4,5};
#endif
struct Poly {
    vector<pair<U,Digits>> coeff;
    int degree,bits;
};
vector<U> mons[18];
void generate(int w,int k,int d,U m){
    if(!k){mons[w].push_back(m+d);return;}
    for(int i=0;d>=0;i++,d-=weights[k])generate(w,k-1,d,m+(U(i)<<(6*k)));
}
U inverse(U a){
    U q=1,a0=a;
    for(U k=p-2;k;k/=2,a=a*a%p)if(k%2)q=q*a%p;
    assert(a0*q%p==1);
    return q;
}
int main(){
    for(U k=2;k*k<=p;k++)assert(p%k);
    for(int w=0;w<=degree;w++)generate(w,N-1,w,0);
    auto &ms=mons[degree];
    reverse(ms.begin(),ms.end());
    int n=ms.size();
    assert(n==count_m);
    unordered_map<U,int> index;
    for(int i=0;i<n;i++)index[ms[i]]=i;
    vector<Poly> inputs;
    int w,t;
    while(cin>>w>>t){
        Poly f;f.degree=w;f.bits=0;
        U m;
        for(int j=0;j<t;j++){
            string s;cin>>m>>s;
            W x=0;
            for(char c:s)if(c!='-'){
                assert(c>='0'&&c<='9'&&x<(W(1)<<120));
                x=x*10+(c-'0');
            }
            int b=0;for(W a=x;a;a/=2)b++;
            f.bits=max(f.bits,b);
            // Store magnitudes in base p and keep the signs separately.
            Digits v;
            for(U &z:v){z=U(x%p);x/=p;}
            assert(!x);
            f.coeff.push_back({m*2+(s[0]=='-'),v});
        }
        inputs.push_back(move(f));
    }
    stable_sort(inputs.begin(),inputs.end(),[](auto&a,auto&b){return a.bits<b.bits;});
    vector<int> pos(n,-1),pc;
    vector<Row> echelon;
    vector<vector<pair<int,unsigned>>> stages;
    vector<vector<pair<int,const Digits*>>> terms;
    int bits=0;
    for(auto&f:inputs)for(U m:mons[degree-f.degree]){
        Row v(n);vector<pair<int,const Digits*>> term;
        for(auto&c:f.coeff){
            int k=index.at(m+(c.first>>1));bool neg=c.first&1;
            v[k]=neg?p-c.second[0]:c.second[0];
            term.emplace_back(neg?-1-k:k,&c.second);
        }
        vector<pair<int,unsigned>> path;
        for(int k=0;k<n;k++){
            U z=v[k]%p;if(!z)continue;
            int j=pos[k];
            if(j<0){
                U a=inverse(z);
                for(int h=0;h<k;h++)v[h]=0;
                for(int h=k;h<n;h++)v[h]=v[h]%p*a%p;
                pos[k]=pc.size();pc.push_back(k);
                echelon.push_back(move(v));terms.push_back(move(term));
                path.emplace_back(pos[k],a);
                stages.push_back(move(path));bits+=f.bits+6;
                break;
            }
            path.emplace_back(j,p-z);
            const auto&b=echelon[j];
            for(int h=k+1;h<n;h++)v[h]+=(p-z)*b[h];
        }
    }
    int r=pc.size();
    // Order the triangular modular solve by pivot position.
    vector<int> ord;
    for(int j:pos)if(j>=0)ord.push_back(j);
    int iterations=bits/19+1;
    cout<<n<<" monomials, "<<r<<" pivots, <2^"<<bits<<", "<<iterations<<" digits."<<endl;
    assert(r==count_r);
    vector<array<int64_t,D>> b(n);
    b[index.at((U(target)<<30)+(target==4?0:2))][0]=1; // second run uses the fourth power
    for(int it=0;it<iterations;it++){
        Row rhs(n),q(r);
        for(int k=0;k<n;k++)rhs[k]=b[k][0];
        for(int j:ord){
            int k=pc[j];U a=(p-rhs[k]%p)%p;
            q[j]=a;
            const auto&v=echelon[j];
            if(a)for(int i=k+1;i<n;i++)rhs[i]+=a*v[i];
        }
        for(int j=r-1;j>=0;j--){
            const auto&path=stages[j];
            U a=q[j]%p*path.back().second%p;
            q[j]=a;
            if(!a)continue;
            for(int i=0;i+1<(int)path.size();i++)q[path[i].first]+=a*path[i].second;
            for(auto&[t,z]:terms[j]){
                int h=t<0?-1-t:t;int64_t c=t<0?-int64_t(a):int64_t(a);
                for(int k=0;k<D;k++)b[h][k]+=c*int64_t((*z)[k]);
            }
        }
        for(auto &v:b){
            // Digits may have either sign until carrying. The last is a signed carry.
            assert(v[0]%int64_t(p)==0);
            int64_t a=v[0]/int64_t(p);
            for(int k=1;k<D;k++){
                a+=v[k];
                int64_t z=a%int64_t(p);if(z<0)z+=p;
                v[k-1]=z;a=(a-z)/int64_t(p);
            }
            assert(a>-5000000000LL&&a<5000000000LL);
            v[D-1]=a;
        }
        if(it%500==0)cerr<<"digit "<<it<<endl;
    }
    cout<<(target==4?"p_reading^4":"b^2 p_reading^5")<<" belongs to the rational ideal."<<endl;
}
