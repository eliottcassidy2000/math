// Reproduction: python erdos_pg23_repair_profiles.py 20 | ./erdos_pg23_repair_exact 20
// Optional second argument runs a single filtered profile index. Positive point lower bounds are exact relaxed certificates.
#include <bits/stdc++.h>
using namespace std;
int line[13][4],pt[13][3];long long p6[13];int nprof;
vector<array<int,13>> perms;
vector<array<int,4>> opt[6];
int layout[13], cnt[6], defs[13], hs[13],h,nh,D,Rlim;
int lbound[14][13][25],val[13],sc[13],chosen[13],inc[13][13];
struct Opt{array<int,4> q; array<int,13> ds;};
vector<Opt> choices[13];
long long nodes,leaves,orbits,prunes;
unordered_set<long long> seen;
int getMin(int norm){
 int a[13],tot=0; for(int i=0;i<nh;i++){a[i]=sc[i];tot+=a[i];}
 sort(a,a+nh);int best=INT_MAX,pref=0;
 for(int k=0;k<=nh;k++){int z=2*k-nh;best=min(best,norm+9*(3*nh+z*z)+6*(2*pref-tot));if(k<nh)pref+=a[k];}
 return best;
}
bool dfs(int z,int norm){
 ++nodes;
 int lb=0;for(int p=0;p<13;p++){lb+=lbound[z][p][val[p]+12];if(lb>8*(Rlim-D)){prunes++;return false;}}
 if(z==h){
  ++leaves;int m=getMin(norm);if(D+m/8<=Rlim){cout<<"WIT "<<D+m/8<<" layout";for(int p=0;p<13;p++)cout<<" "<<layout[p];cout<<" V ";for(int p=0;p<13;p++)cout<<" "<<val[p];cout<<" choices ";for(int p=0;p<h;p++)cout<<" "<<defs[p]<<":"<<chosen[p];cout<<endl;return true;}return false;
 }
 int lp=defs[z];for(int k=0;k<(int)choices[z].size();k++){
  auto &o=choices[z][k]; int no=norm;
  for(int i=0;i<4;i++){int j=line[lp][i],q=o.q[i];no+=2*val[j]*q+q*q;val[j]+=q;}
  for(int i=0;i<nh;i++)sc[i]+=o.ds[i];chosen[z]=k;
  if(dfs(z+1,no)) return true;
  for(int i=0;i<nh;i++)sc[i]-=o.ds[i];for(int i=0;i<4;i++)val[line[lp][i]]-=o.q[i];
 }
 return false;
}
bool process(){
 ++orbits;h=nh=0;int rem[13]={},isdef[13]={};
 for(int i=0;i<13;i++)if(layout[i]){isdef[i]=1;for(int p:line[i])rem[p]++;h++;}else hs[nh++]=i;
 for(int z=0;z<h;z++){
  int best=-1,bv=-1;
  for(int i=0;i<13;i++)if(isdef[i]){int v=0;for(int p:line[i])v+=100/(rem[p]*rem[p]);if(z==0)v+=(int)opt[layout[i]].size();if(v>bv){bv=v;best=i;}}
  defs[z]=best;isdef[best]=0;for(int p:line[best])rem[p]--;
 }
 for(int z=0;z<h;z++){
  int i=defs[z];choices[z].clear();for(auto q:opt[layout[i]]){
   if(z==0&&q[0]<0)continue;
   Opt o;o.q=q;for(int j=0;j<nh;j++)o.ds[j]=q[inc[i][hs[j]]];choices[z].push_back(o);
  }
 }
 bool present[14][13][25]={};
 for(int p=0;p<13;p++){int c=0;for(int j=0;j<nh;j++)for(int t:line[hs[j]])if(t==p)c++;for(int r=0;r<=c;r++)present[h][p][3*(2*r-c)+12]=1;}
 for(int z=h-1;z>=0;z--){
  int lp=defs[z];for(int p=0;p<13;p++){
   int idx=-1;for(int j=0;j<4;j++)if(line[lp][j]==p)idx=j;
   if(idx<0){copy(present[z+1][p],present[z+1][p]+25,present[z][p]);continue;}
   bool possible[7]={};for(auto q:opt[layout[lp]])possible[q[idx]+3]=1;
   for(int a=0;a<25;a++)if(present[z+1][p][a])for(int q=-3;q<=3;q++)if(possible[q+3]&&a+q>=0&&a+q<25)present[z][p][a+q]=1;
  }
 }
 for(int z=0;z<=h;z++)for(int p=0;p<13;p++)for(int x=-12;x<=12;x++){int b=100000;for(int r=-12;r<=12;r++)if(present[z][p][r+12])b=min(b,(x+r)*(x+r));lbound[z][p][x+12]=b;}
 fill(val,val+13,0);fill(sc,sc+13,0);return dfs(0,0);
}
bool layouts(int i,long long code){
 if(i==13){if(seen.count(code))return false;for(auto &p:perms){long long s=0;for(int j=0;j<13;j++)s+=layout[j]*p6[p[j]];seen.insert(s);}return process();}
 for(int k=0;k<6;k++)if(cnt[k]){cnt[k]--;layout[i]=k;if(layouts(i+1,code+k*p6[i]))return true;cnt[k]++;}return false;
}
int main(int argc,char **argv){
 Rlim=argc>1?atoi(argv[1]):20;cin>>nprof;for(auto &p:pt)for(int &x:p)cin>>x;for(auto &l:line)for(int &v:l)cin>>v;
 for(int z=0;z<19683;z++){int q=z,a[9];for(int &x:a){x=q%3;q/=3;}int first=0;for(int x:a)if(x){first=x;break;}if(first!=1)continue;int det=a[0]*(a[4]*a[8]-a[5]*a[7])-a[1]*(a[3]*a[8]-a[5]*a[6])+a[2]*(a[3]*a[7]-a[4]*a[6]);if(det%3==0)continue;array<int,13> p;
 for(int i=0;i<13;i++){int v[3]={};for(int j=0;j<3;j++)for(int k=0;k<3;k++)v[j]=(v[j]+a[3*j+k]*pt[i][k])%3;int f=0;for(int x:v)if(x){f=x;break;}if(f==2)for(int &x:v)x=x*2%3;for(int j=0;j<13;j++)if(equal(v,v+3,pt[j]))p[i]=j;}perms.push_back(p);}
 assert(perms.size()==5616);p6[0]=1;for(int i=1;i<13;i++)p6[i]=p6[i-1]*6;
 for(int i=0;i<13;i++)for(int j=0;j<13;j++){inc[i][j]=-1;for(int z=0;z<4;z++)for(int w=0;w<4;w++)if(line[i][z]==line[j][w])inc[i][j]=z;}
 vector<pair<int,int>> E;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)E.emplace_back(i,j);
 for(int mask=0;mask<64;mask++){array<int,4> q={};for(int k=0;k<6;k++){auto [i,j]=E[k];int s=mask>>k&1?1:-1;q[i]+=s;q[j]+=s;}int d=count_if(q.begin(),q.end(),[](int a){return abs(a)==1;}),sum=accumulate(q.begin(),q.end(),0);int t=d==0?0:d==2?1:d==3?(sum?2:3):sum?4:5;if(find(opt[t].begin(),opt[t].end(),q)==opt[t].end())opt[t].push_back(q);}
 long long totalnodes=0,totalprunes=0,totalleaves=0,totalorbits=0;int used=0;
 for(int t=0;t<nprof;t++){
  int h0=0;for(int i=1;i<6;i++){cin>>cnt[i];h0+=cnt[i];}cin>>D;cnt[0]=13-h0;if(D>Rlim)continue;int idx=argc>2?atoi(argv[2]):-1;if(idx>=0&&t!=idx)continue;
  array<int,6> orig;copy(cnt,cnt+6,orig.begin());nodes=leaves=prunes=orbits=0;seen.clear();bool w=layouts(0,0);cout<<"profile "<<t<<" D "<<D<<" x";for(int i=1;i<6;i++)cout<<" "<<orig[i];cout<<" orbits "<<orbits<<" nodes "<<nodes<<" pruned "<<prunes<<" leaves "<<leaves<<" hit "<<w<<endl;
  if(w)return 1;totalnodes+=nodes;totalorbits+=orbits;totalprunes+=prunes;totalleaves+=leaves;used++;
 }
 cout<<"ALL "<<used<<" orbits "<<totalorbits<<" nodes "<<totalnodes<<" pruned "<<totalprunes<<" leaves "<<totalleaves<<endl;
}
