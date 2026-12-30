// Independent program, written by a reviewing agent before it read the main programs. Comments below are in French.
// Usage: classes 1 n (writes the polynomials); classes 2 n (decides every graph)
// Classes : crible par orbites completes sur les 2^(n(n-1)) graphes etiquetes (bitmap), somme des orbites en controle.
// Supports : s_i^sigma = det( (I+tN)_sigma, colonne i remplacee par 1 ).
//   sigma dans FP <=> s_i^sigma tous de meme signe e (i dans sigma) et s_k^{sigma+k} de signe -e (k hors sigma).
// Aucun filtre : tous les graphes sont decides, sur une partition globale de t>2 par tous les nombres algebriques.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef long long ll; typedef unsigned u32; typedef array<ll,6> V;
int bitpos(int n,int i,int j){return i*(n-1)+(j<i?j:j-1);} // arete j->i
bool edge(u32 g,int n,int i,int j){return g>>bitpos(n,i,j)&1;}
struct H{size_t operator()(const V&v)const{size_t h=1469598103934665603ULL;for(ll x:v){h^=(size_t)x;h*=1099511628211ULL;h^=h>>29;}return h;}};
ll detp(int n,const ll a[6][6]){ // programmation dynamique sur les sous-ensembles de colonnes
  ll f[64];f[0]=1;for(int S=1;S<1<<n;S++){int r=__builtin_popcount(S)-1;ll s=0;
    for(int c=0;c<n;c++)if(S>>c&1&&a[r][c]){ll x=a[r][c]*f[S^(1<<c)];s+=(__builtin_popcount(S>>(c+1))&1)?-x:x;}f[S]=s;}
  return f[(1<<n)-1];}
void polys(u32 g,int n,V*out){ // valeurs en t=0..5 (degre <=5)
  for(int t=0;t<6;t++){ll a[6][6];for(int i=0;i<n;i++)for(int j=0;j<n;j++)a[i][j]=i==j?1:(edge(g,n,i,j)?0:t);
    for(int c=0;c<n;c++){ll b[6][6];memcpy(b,a,sizeof a);for(int i=0;i<n;i++)b[i][c]=1;out[c][t]=detp(n,b);}}}
vector<u32> classes(int n,vector<int>*osz=0){int m=n*(n-1);size_t N=1ull<<m;vector<uint64_t> bm(N/64+1);
  vector<array<int,30>> P;vector<int>p(n);iota(p.begin(),p.end(),0);
  do{array<int,30>q{};for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j)q[bitpos(n,i,j)]=bitpos(n,p[i],p[j]);P.push_back(q);}while(next_permutation(p.begin(),p.end()));
  // tables par paquets de 10 bits
  int F=P.size();vector<array<array<u32,1024>,3>> T(F);for(int f=0;f<F;f++)for(int b=0;b<3;b++)for(int x=0;x<1024;x++){u32 y=0;for(int k=0;k<10;k++)if(x>>k&1&&10*b+k<m)y|=1u<<P[f][10*b+k];T[f][b][x]=y;}
  vector<u32> R;size_t tot=0;vector<u32> orb(F);
  for(size_t g=0;g<N;g++){if(bm[g>>6]>>(g&63)&1)continue;R.push_back(g);int o=0;
    for(int f=0;f<F;f++){u32 h=T[f][0][g&1023]|T[f][1][g>>10&1023]|T[f][2][g>>20&1023];uint64_t&w=bm[h>>6];if(!(w>>(h&63)&1)){w|=1ull<<(h&63);o++;}}
    tot+=o;if(osz)osz->push_back(o);if(720%o&&n==6)abort();}
  fprintf(stderr,"n=%d classes=%zu somme des orbites=%zu attendu=%zu\n",n,R.size(),tot,N);if(tot!=N)abort();return R;}
int main(int c,char**v){int mode=atoi(v[1]),n=atoi(v[2]);vector<u32> R=classes(n);
  unordered_map<V,int,H> id;vector<V> L;auto get=[&](const V&x){auto it=id.find(x);if(it!=id.end())return it->second;int k=L.size();id[x]=k;L.push_back(x);return k;};
  vector<vector<int>> tab(6);for(int k=1;k<=min(n,5);k++){u32 N=1u<<(k*(k-1));tab[k].resize((size_t)N*k);for(u32 g=0;g<N;g++){V o[6];polys(g,k,o);for(int i=0;i<k;i++)tab[k][(size_t)g*k+i]=get(o[i]);}}
  vector<int> full(R.size()*n);{vector<V> o(R.size()*n);
   #pragma omp parallel for schedule(dynamic,4096)
   for(size_t a=0;a<R.size();a++)polys(R[a],n,&o[a*n]);
   for(size_t a=0;a<o.size();a++)full[a]=get(o[a]);}
  string fn="poly"+to_string(n)+".txt";
  if(mode==1){ofstream f(fn);for(auto&x:L){for(ll y:x)f<<y<<" ";f<<"\n";}fprintf(stderr,"polynomes distincts %zu\n",L.size());return 0;}
  // racines : ligne = signe_initial nb (rang flip)*
  vector<int> s0(L.size());vector<vector<pair<int,int>>> rt(L.size());ifstream f("rac"+to_string(n)+".txt");for(size_t a=0;a<L.size();a++){int k;f>>s0[a]>>k;rt[a].resize(k);for(auto&p:rt[a])f>>p.first>>p.second;}if(!f)abort();
  // position 2c = cellule c (entre rangs c-1 et c), 2c+1 = point de rang c
  auto sg=[&](int a,int pos){int s=s0[a];for(auto&p:rt[a]){int q=2*p.first+1;if(pos==q)return 0;if(pos<q)break;if(p.second)s=-s;}return s;};
  int full_=(1<<n)-1;vector<string> out(R.size());ll impair_ko=0,cell=0,maxcrit=0;
  #pragma omp parallel for schedule(dynamic,512) reduction(+:impair_ko,cell) reduction(max:maxcrit)
  for(size_t a=0;a<R.size();a++){u32 g=R[a];static thread_local int ids[64][6];
    for(int S=1;S<=full_;S++){int e[6],k=0;for(int i=0;i<n;i++)if(S>>i&1)e[k++]=i;
      if(S==full_){for(int i=0;i<n;i++)ids[S][i]=full[a*n+i];continue;}
      u32 h=0;for(int i=0;i<k;i++)for(int j=0;j<k;j++)if(i!=j&&edge(g,n,e[i],e[j]))h|=1u<<bitpos(k,i,j);
      for(int i=0;i<k;i++)ids[S][e[i]]=tab[k][(size_t)h*k+i];}
    vector<int> cr;for(int S=1;S<=full_;S++)for(int i=0;i<n;i++)if(S>>i&1)for(auto&p:rt[ids[S][i]])cr.push_back(p.first);
    sort(cr.begin(),cr.end());cr.erase(unique(cr.begin(),cr.end()),cr.end());maxcrit=max<ll>(maxcrit,cr.size());
    vector<int> pos;pos.push_back(0);for(int r:cr){pos.push_back(2*r+1);pos.push_back(2*r+2);}
    // etat : cellule K / .  ; point : K (seul le plein), f (plein + support propre faible), d (support tout nul), .
    string st;bool any=false;
    for(int q:pos){static thread_local signed char s[64][6];for(int S=1;S<=full_;S++)for(int i=0;i<n;i++)if(S>>i&1)s[S][i]=sg(ids[S][i],q);
      int cnt=0;bool fl=false,weak=false,zero=false;
      for(int S=1;S<=full_;S++){int i0=__builtin_ctz(S),e=s[S][i0];bool allz=true,ok=e!=0;for(int i=0;i<n;i++)if(S>>i&1){if(s[S][i])allz=false;if(s[S][i]!=e)ok=false;}
        if(allz)zero=true;if(!ok)continue;bool strict=true;for(int k=0;k<n&&ok;k++)if(!(S>>k&1)){int u=s[S|1<<k][k];if(u==e)ok=false;if(!u)strict=false;}
        if(!ok)continue;cnt++;if(S==full_)fl=true;else if(!strict)weak=true;}
      char ch;if(q%2==0){cell++;if(!(cnt&1))impair_ko++;ch=(fl&&cnt==1)?'K':'.';}
      else ch=(fl&&cnt==1&&!zero)?'K':(fl&&weak)?'f':zero?'d':'.';
      if(ch=='K'&&q%2==0)any=true;st+=ch;}
    if(!any)continue;
    // intervalles ouverts maximaux (points interieurs fusionnes) + points interieurs non K
    ostringstream o;o<<g<<" ";string in;for(size_t p=0;p<st.size();p++)if(p%2==0&&st[p]=='K'){size_t b=p;string w;while(b+2<st.size()&&st[b+2]=='K'){if(st[b+1]!='K')w+=" "+to_string((pos[b+1]-1)/2)+string(1,st[b+1]);b+=2;}
        o<<"["<<(p?to_string((pos[p-1]-1)/2):"-")<<","<<(b+1<st.size()?to_string((pos[b+1]-1)/2):"-")<<"]";in+=w;p=b;}
    o<<" |"<<in;out[a]=o.str();}
  ofstream z("noyaux"+to_string(n)+".txt");ll k=0;for(auto&x:out)if(x.size()){z<<x<<"\n";k++;}
  fprintf(stderr,"n=%d noyaux=%lld cellules=%lld parite KO=%lld max critiques/graphe=%lld\n",n,k,cell,impair_ko,maxcrit);}
