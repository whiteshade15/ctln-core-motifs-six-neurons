// CTLN on n vertices: enumerates the isomorphism classes of digraphs (canonical form = minimum over the n! relabellings), removes
// exactly those that this sufficient integer test shows are NEVER core motifs, and writes the others. Usage: filter n candidates.txt [all_classes.bin]
// bit (i,j) = 1: edge j->i; N[i][j] = 1 if it is absent. t = 1 + delta/eps > 2. (I+tN)y = 1, y = P/D.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef long long ll; typedef array<ll,7> Po; // degree <= 6
int n;
static inline int sg(const Po&p){ // constant sign on t>2 (sufficient test): coefficients of p(2+s)
  Po q=p; for(int i=0;i<7;i++)for(int j=5;j>=i;j--)q[j]+=2*q[j+1];
  bool a=0,b=0; for(ll c:q){a|=c>0;b|=c<0;} return a&&!b?1:(b&&!a?-1:0);}
static Po det(int m,const int*A){ // A[i*m+j] : 0->0, 1->1, 2->t
  static thread_local Po d[64]; for(int S=0;S<(1<<m);S++)d[S].fill(0); d[0][0]=1;
  for(int S=1;S<(1<<m);S++){int r=__builtin_popcount(S)-1;
    for(int c=0;c<m;c++)if(S>>c&1){int a=A[r*m+c]; if(!a)continue; const Po&u=d[S^(1<<c)];
      int s=__builtin_popcount(S>>(c+1))&1?-1:1; if(a==1)for(int i=0;i<7;i++)d[S][i]+=s*u[i]; else for(int i=0;i<6;i++)d[S][i+1]+=s*u[i];}}
  return d[(1<<m)-1];}
struct T{int32_t c[7][7];}; vector<T> tab[7];
static void calc(int m,int code,Po&D,Po*P){int A[36];int k=0;
  for(int i=0;i<m;i++)for(int j=0;j<m;j++){ if(i==j)A[i*m+j]=1; else{A[i*m+j]=(code>>k&1)?0:2;k++;}}
  D=det(m,A); for(int c=0;c<m;c++){int B[36];memcpy(B,A,sizeof B);for(int i=0;i<m;i++)B[i*m+c]=1;P[c]=det(m,B);} }
int main(int ac,char**av){ n=atoi(av[1]); int M=n*(n-1);
  for(int m=1;m<n;m++){int K=m*(m-1);tab[m].resize(1<<K);
    #pragma omp parallel for
    for(int g=0;g<(1<<K);g++){Po D,P[6];calc(m,g,D,P);for(int i=0;i<7;i++){tab[m][g].c[0][i]=D[i];for(int a=0;a<m;a++)tab[m][g].c[a+1][i]=P[a][i];}}}
  // enumeration: add one vertex at a time
  auto idx=[](int m,int i,int j){return i*(m-1)+(j>i?j-1:j);};
  vector<unsigned> cur={0};
  for(int m=2;m<=n;m++){int K=m*(m-1);vector<vector<unsigned>> tb;int nb=(K+9)/10;
    vector<int>p(m);iota(p.begin(),p.end(),0);vector<array<vector<unsigned>,3>> L;
    do{array<vector<unsigned>,3>t;for(int b=0;b<3;b++){t[b].assign(1024,0);for(int v=0;v<1024;v++)for(int e=0;e<10;e++)if((v>>e&1)&&b*10+e<K){int x=b*10+e,i=x/(m-1),j=x%(m-1);if(j>=i)j++;t[b][v]|=1u<<idx(m,p[i],p[j]);}}L.push_back(t);}while(next_permutation(p.begin(),p.end()));
    vector<unsigned> all;
    #pragma omp parallel
    {vector<unsigned> l;
     #pragma omp for schedule(dynamic,16)
     for(size_t a=0;a<cur.size();a++){unsigned b=0;for(int i=0;i<m-1;i++)for(int j=0;j<m-1;j++)if(i!=j&&(cur[a]>>idx(m-1,i,j)&1))b|=1u<<idx(m,i,j);
      for(int e=0;e<(1<<(2*(m-1)));e++){unsigned g=b;for(int i=0;i<m-1;i++){if(e>>i&1)g|=1u<<idx(m,i,m-1);if(e>>(m-1+i)&1)g|=1u<<idx(m,m-1,i);}
       unsigned be=~0u;for(auto&t:L){unsigned r=t[0][g&1023]|t[1][g>>10&1023]|t[2][g>>20];if(r<be)be=r;}l.push_back(be);}
      if(l.size()>4000000){sort(l.begin(),l.end());l.erase(unique(l.begin(),l.end()),l.end());}}
     sort(l.begin(),l.end());l.erase(unique(l.begin(),l.end()),l.end());
     #pragma omp critical
     all.insert(all.end(),l.begin(),l.end());}
    sort(all.begin(),all.end());all.erase(unique(all.begin(),all.end()),all.end());cur=all;fprintf(stderr,"n=%d classes=%zu\n",m,cur.size());}
  vector<char> st(cur.size());
  #pragma omp parallel for schedule(dynamic,256)
  for(size_t z=0;z<cur.size();z++){unsigned g=cur[z];bool e[6][6]={};for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j)e[i][j]=g>>idx(n,i,j)&1;
    bool kill=0;
    for(int S=1;S<(1<<n)-1&&!kill;S++){int v[6],m=0;for(int i=0;i<n;i++)if(S>>i&1)v[m++]=i;
      int c=0,k=0;for(int a=0;a<m;a++)for(int b=0;b<m;b++)if(a!=b){c|=(int)e[v[a]][v[b]]<<k;k++;}
      const T&t=tab[m][c];Po D;for(int i=0;i<7;i++)D[i]=t.c[0][i];int s=sg(D);if(!s)continue;bool ok=1;
      for(int a=0;a<m&&ok;a++){Po q;for(int i=0;i<7;i++)q[i]=t.c[a+1][i];ok=sg(q)==s;}
      for(int x=0;x<n&&ok;x++)if(!(S>>x&1)){Po q;for(int i=0;i<7;i++)q[i]=-D[i];for(int a=0;a<m;a++)if(!e[x][v[a]])for(int i=0;i<6;i++)q[i+1]+=t.c[a+1][i];ok=sg(q)==s;}
      if(ok)kill=1;}
    if(kill){st[z]=1;continue;}
    Po D,P[6];int c=0,k=0;for(int a=0;a<n;a++)for(int b=0;b<n;b++)if(a!=b){c|=(int)e[a][b]<<k;k++;}
    calc(n,c,D,P);bool a=0,b=0;for(int i=0;i<n;i++){int s=sg(P[i]);a|=s>0;b|=s<0;}if(a&&b)st[z]=2;}
  if(ac>3){FILE*h=fopen(av[3],"wb");fwrite(cur.data(),4,cur.size(),h);fclose(h);}
  ll c[3]={};FILE*f=fopen(av[2],"w");for(size_t z=0;z<cur.size();z++){c[(int)st[z]]++;if(!st[z])fprintf(f,"%u\n",cur[z]);}fclose(f);
  printf("n=%d classes=%zu removed_proper_support=%lld removed_full_support=%lld candidates=%lld\n",n,cur.size(),c[1],c[2],c[0]);}
