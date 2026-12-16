#include<bits/stdc++.h>
using namespace std;
using vi=vector<int>; using Mat=vector<vi>; using ll=long long; using vl=vector<ll>;using P=map<vi,int>;
#ifndef PRIME
#define PRIME 1009
#endif
const int p=PRIME;
int red(ll x){int a=x%p;return a<0?a+p:a;}
int inv(int a){assert(a);int r=1;for(int i=p-2;i;i/=2,a=a*a%p)if(i%2)r=r*a%p;return r;}
P add(P x,const P& y,int v=1){for(auto& [k,c]:y)if(!(x[k]=red(x[k]+c*v)))x.erase(k);return x;}
P mul(const P& x,const P& y){P r;for(auto&[i,a]:x)for(auto&[j,b]:y){vi w=i;w.insert(w.end(),j.begin(),j.end());sort(w.begin(),w.end());r[w]=red(r[w]+a*b);}return r;}
P scale(const P& x,int v){return add({},x,v);}
P dif(const P& x,int k){
 P r;
 for(auto&[i,a]:x){vi w=i;auto it=find(w.begin(),w.end(),k);if(it==w.end())continue;int m=count(w.begin(),w.end(),k);w.erase(it);r[w]=m*a%p;}
 return r;
}
P state[23],G[3][21],H[17];
vector<pair<int,int>> sel; Mat ainv;
void readin(){
 int im=1;while(im<p&&im*im%p!=p-1)im++;assert(im<p);
 if(p==1013)im=p-im;
 cout<<"mod "<<p<<" i "<<im<<endl;
 vi C(23);C[0]=1;C[2]=C[6]=im;C[8]=p-1;
 for(int i=0;i<23;i++){if(i>=2)state[i][{i-2}]=1;if(C[i])state[i][{}]=C[i];}
 ifstream f("terms");
 auto read=[&](){int n;f>>n;P F;while(n--){ll a,b;int l,k;f>>a>>b>>l;P w={{{},red(a)*inv(red(b))%p}};
 while(l--){f>>k;w=mul(w,state[k]);}
 F=add(move(F),w);}assert(f);return F;};
 P V[3][23],R[23];for(auto& a:V)for(auto& b:a)b=read();for(auto& a:R)a=read();for(auto& a:H)a=read();
 for(int i=0;i<3;i++)for(int j=0;j<23;j++){
 int w=j<9?1:j<18?2:3;
 auto A=add(mul(R[1],V[i][j]),mul(V[i][1],R[j]),-1);
 auto B=add(mul(R[1],V[i][0]),mul(V[i][1],R[0]),-1);
 A=add(move(A),mul(B,state[j]),-w);
 assert(!A.count({})); if(j<2){assert(A.empty());continue;}
 G[i][j-2]=move(A);}
 for(auto&a:H)assert(!a.count({}));
 // row choice for IFT
 Mat rows; vi piv;
 for(int i:vi{-1,(p==1009?0:1),(p==1009?1:0),2})for(int kk=0;kk<17;kk++){ int k=p==1009?kk:16-kk;
 vi a(28);
 for(int j=0;j<14;j++){
 if(i<0)a[j]=H[k][{7+j}];
 else for(int h=0;h<21;h++)a[j]=red(a[j]+H[k][{h}]*G[i][h][{7+j}]);}
 for(int l=0;l<(int)rows.size();l++){int r=a[piv[l]];for(int j=0;j<14;j++)a[j]=red(a[j]-r*rows[l][j]);}
 int r=0;while(r<14&&!a[r])r++;if(r==14)continue;
 int b=inv(a[r]);for(auto& x:a)x=x*b%p;
 rows.push_back(a);piv.push_back(r);sel.push_back({i,k});}
 assert(rows.size()==14);
 for(auto [i,k]:sel)cout<<i<<":"<<k<<" ";cout<<endl;
 for(int l=0;l<14;l++){
 auto [i,k]=sel[l];vi a(28);
 for(int j=0;j<14;j++){
 if(i<0)a[j]=H[k][{7+j}];
 else for(int h=0;h<21;h++)a[j]=red(a[j]+H[k][{h}]*G[i][h][{7+j}]);}
 a[14+l]=1;ainv.push_back(a);}
 for(int k=0;k<14;k++){
 int i=k;while(i<14&&!ainv[i][k])i++;assert(i<14);swap(ainv[i],ainv[k]);int b=inv(ainv[k][k]);
 for(auto&x:ainv[k])x=x*b%p;
 for(int j=0;j<14;j++)if(k!=j){int r=ainv[j][k];for(int a=0;a<28;a++)ainv[j][a]=red(ainv[j][a]-r*ainv[k][a]);}}
}
using idx=uint64_t;
int cap,N;
vi start,degree;
vector<idx> mon;
unordered_map<idx,int> pos;
Mat prod;
const int ny=7;
idx unit(int i){return 1ULL<<(8*i);}
void listmon(idx t,int j,int n,int d){
 if(!n){pos[t]=mon.size();mon.push_back(t);degree.push_back(d);return;}
 for(int k=j;k<ny;k++)listmon(t+unit(k),k,n-1,d);
}
void init(int deg){
 cap=deg;for(int i=0;i<=cap;i++){start.push_back(mon.size());listmon(0,0,i,i);}start.push_back(mon.size());N=mon.size();prod.resize(N);
 for(int i=0;i<N;i++){for(int j=0;j<start[cap-degree[i]+1];j++)prod[i].push_back(pos.at(mon[i]+mon[j]));}
}
vi Z[14],F[3][21],R[17];map<vi,vi> cache; int limit;
void mult(vl&r,const vi&a,const vi&b,int s=1){
 for(int i=0;i<start[limit+1];i++)if(a[i]){
 ll v=a[i]*s;for(int j=0;j<start[limit-degree[i]+1];j++)r[prod[i][j]]+=v*b[j];}}
vi rem(const vl&v){vi a(v.size());transform(v.begin(),v.end(),a.begin(),red);return a;}
const vi& zprod(const vi&k){
 if(k.size()==1)return Z[k.front()-7];
 if(cache.count(k))return cache.at(k);
 vl r(start[limit+1]);if(k.empty())r[0]=1;
 else mult(r,zprod(vi(k.begin()+1,k.end())),Z[k.front()-7]);
 return cache[k]=rem(r);}
vi ev(const P&A){
 vl r(start[limit+1]);
 for(auto&[k,v]:A)if(v&&(int)k.size()<=limit){
 auto t=lower_bound(k.begin(),k.end(),7);
 idx m=0;for(auto i=k.begin();i<t;i++)m+=unit(*i);int a=pos.at(m);
 if(t==k.end())r[a]+=v;else{
 const vi& b=zprod(vi(t,k.end()));
 for(int j=0;j<start[limit-degree[a]+1];j++)r[prod[a][j]]+=v*b[j];}}
 return rem(r);}
vi deriv(const vi& a,int i){
 vl b(start[limit+1]);
 for(int k=1;k<start[limit+1];k++)if(a[k])for(int l=0;l<ny;l++){
 int r=(mon[k]>>(8*l))&255;if(!r)continue;
 int j=pos.at(mon[k]-unit(l));
 int c=r*a[k];for(int h=1;h<start[limit+1-degree[j]];h++)b[prod[j][h]]+=ll(c)*F[i][l][h];}
 return rem(b);}
Mat build(){
 cache.clear();
 for(int i=0;i<3;i++)for(int j=0;j<21;j++)F[i][j]=ev(G[i][j]);
 for(int k=0;k<17;k++)R[k]=ev(H[k]);
 Mat eq;
 for(auto [i,k]:sel){
 if(i<0)eq.push_back(R[k]);
 else{
 vl r(start[limit+1]);for(int j=0;j<21;j++)mult(r,ev(dif(H[k],j)),F[i][j]);
 eq.push_back(rem(r));}}
 return eq;}
Mat graph(){
 for(auto&z:Z)z.resize(N);
 for(limit=1;limit<=cap;limit++){
 Mat E=build();
 for(int i=0;i<14;i++)for(int m=start[limit];m<start[limit+1];m++){
 ll v=0;for(int k=0;k<14;k++)v-=ll(ainv[i][14+k])*E[k][m];Z[i][m]=red(v);}
 cout<<"degree "<<limit<<" terms "<<start[limit+1]<<""<<endl;}
 limit=cap;
 for(auto r:build())for(int i:r)assert(!i);
 Mat out;for(auto a:R)out.push_back(a);
 for(int i=0;i<3;i++)for(int k=0;k<14;k++){vi a=deriv(Z[k],i);for(int j=0;j<N;j++)a[j]=red(F[i][k+7][j]-a[j]);out.push_back(a);}
 return out;
}


Mat B;deque<int> Q;
void insertRow(const vi&a){
 vl v(a.begin(),a.end());
 for(int j=0;j<N;j++){
 int b=red(v[j]);if(!b)continue;
 if(!B[j].empty()){
 for(int k=j;k<N;k++)v[k]-=ll(b)*B[j][k];
 }else{
 vi r(N);b=inv(b);for(int k=j;k<N;k++)r[k]=red(v[k])*b%p;
 B[j]=move(r);Q.push_back(j);return;}}
}
void active(bool field){
 while(!Q.empty()){
 int j=Q.front();Q.pop_front();auto&v=B[j];
 if(field)for(int i=0;i<3;i++)insertRow(deriv(v,i));
 if(degree[j]<cap)for(int k=1;k<=ny;k++){
 vi a(N);for(int m=j;m<start[cap];m++)a[prod[k][m]]=v[m];
 insertRow(a);}}
}
void show(int num){
 cout<<"cuts "<<num<<":";
 for(int d=0;d<=cap;d++){int s=0;for(int j=start[d];j<start[d+1];j++)s+=B[j].empty();cout<<" "<<s;}
 cout<<""<<endl;
}
int main(){
 assert(p==1009||p==1013);readin();init(6);Mat W=graph();B.resize(N);
 for(auto&a:W)insertRow(a);
 active(true);show(0);
 // The cut is imposed only after the uncut invariant ideal has been computed.
 vi a(N);a[1]=a[2]=1;
 insertRow(a);active(false);show(1);
 for(int k=start[cap];k<N;k++)assert(!B[k].empty());
}
