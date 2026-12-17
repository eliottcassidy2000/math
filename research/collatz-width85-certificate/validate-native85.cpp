#include<bits/stdc++.h>
using namespace std;using I=__int128_t;
I num(const string&s){I n=0;for(char c:s)if(c!='-')n=10*n+c-'0';return s[0]=='-'?-n:n;}
I mod(I x,I q){x%=q;return x<0?x+q:x;}
I power(I a,I b,I q){I x=1;for(;b;b>>=1,a=a*a%q)if(b&1)x=x*a%q;return x;}
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 I P3[86],P2[86];P2[0]=P3[0]=1;for(int h=1;h<81;h++)P2[h]=P2[h-1]*2,P3[h]=P3[h-1]*3;for(int h=81;h<=85;h++)P2[h]=P2[h-1]*2;
 I M=P3[25],j=14755320499LL*16,seed=(32*P3[20]+92064214136LL)*power(j,(M/3)*2-1,M)%M;
 I a[26][86];for(int h=1;h<=25;h++)for(int m=0;m<=85;m++)a[h][m]=27*mod(P2[85-m],P3[h])*seed%P3[h];
 string ds,xs,ys,ws;int l,r,h;I prev=-1;map<int,int> count;
 while(cin>>r>>l>>h>>ds>>xs>>ys>>ws){
  I w=num(ws);assert(r==4&&l==85&&prev<w&&w<P2[84]);prev=w;
  I d=-14;int k=0;
  for(int m=83;m>=0;m--){d*=2;if((w>>m)&1){d-=P3[k++];if(k<=25)assert(mod(d+a[k][m],P3[k])==0);}}
  assert(k==h&&d==num(ds)&&num(xs)==27*(P2[85]+P3[h])&&num(ys)==d-7*P3[h]);
  assert(27*P2[85]<16*P3[h]);count[h]++;
 }
 int total=0;for(auto [h,n]:count)total+=n,cout<<h<<':'<<n<<' ';cout<<"total:"<<total<<endl;
}
