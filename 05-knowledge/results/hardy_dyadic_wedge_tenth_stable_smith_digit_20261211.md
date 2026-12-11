# The tenth dyadic wedge Smith digit: exact eventual intercept

For the raw trimmed signed wedge at modulus 2^k, the multiplicity at Smith valuation k−10 is **171k−1712 for every k≥67**. This proves the intercept of the eventual line, not just its slope. The formula had already been checked directly by [Riemann](riemann_dyadic_wedge_eighth_full_ninth_stable_smith_digits_20261211.md) for 12≤k≤17 (with raw multiplicity 170 for k=11). A separate direct census here extends the contiguous checked band through k=25; the later [finite closure](hardy_dyadic_wedge_tenth_smith_finite_gap_closed_20261211.md) checks every k=11,…,66, proving the line for all k≥12.

## Cap localization and exact stationarity

Use the [capped strip presentation](hardy_dyadic_wedge_exact_fifth_sixth_inverse_smith_digits_20261211.md) for A_k=2^(k−1)G_k^(−1). Here R=10, m=k−3, modulus 1024, half-width 512, and band 12. The full body is on row sites 24 through m−24, each with one 513-wide block. After the triangular high-flag change, a high flag at index h has the profile given by its original profile at h with multiplier −1 and the preceding high profiles with multipliers −2^(a−1) at lag a. Terms at lag ≥11 are zero mod 1024. The only nonunit conductor diagonals are offsets 0 through 10 and the high/high flag lies on offsets 2 through 12. Low flags have length at most 10, so two of them cannot reach the convolution diagonal m−2 once k≥67. The transformed constant profile is −2^(h−10), supported only on the first ten high rows mod 1024. The remaining low/high interactions depend only on the low flag and displacement from the far end. Corrections at m,m−1, signed unit couplings through conductor p≤12, and truncated shell sizes likewise depend only on their distances from an end. Thus the two caps and the translated interior stencil are independent of k throughout the stated range. After retirement the retained columns are the fixed left columns and the relative 12-block moving window. The generated coordinate lists and all stencil/cap entries for orders 76 and 77 agree byte for byte, aside from the moving stage count in the header.

The retained module is represented by a reduced list of rows over Z/1024. To retire a coordinate, select its least-valuation pivot, normalize its odd part, remove multiples from the other rows, and retain the pivot's annihilator multiple. This computes the kernel of projection to that coordinate, contributing 10−v to the image-log weight for a pivot of valuation v. In the body obtain the following literal module replay:

| Last body step | Retired image-log weight | Generators | Equal to previous full list? |
|---:|---:|---:|:---|
| 36 | 1023 | 4410 | no |
| 37 | 1791 | 4408 | no |
| 38 | 2496 | 4408 | no |
| 39 | 3186 | 4408 | no |
| 40 | 3873 | 4408 | yes |

The equality is coordinate by coordinate in all 4,408 rows, not a hash or rank test. From step 40 the same deterministic update repeats with image-log increment 687, and the same final cap acts. The final capped elimination gives **I₁₀(76)=46626**. Since the last step at order k is k−27, we obtain I₁₀(k)=687k−5586 for k≥67. The preceding weights are I₉(k)=345k−2491 and I₈(k)=174k−1108, so the valuation-nine count in the scaled inverse, equivalently the multiplicity at k−10 in G_k, is I₁₀−2I₉+I₈=171k−1712. The [all-depth slope theorem](https://github.com/eliottcassidy2000/math/commit/7c388450c48cbf1a09060d2cef78be74465f5931) is independent of this finite-cap certificate.

## Replay

Save the following blocks as templates.cjs, replay.cpp, and census.cpp. On a little-endian machine, use Node and g++ with about 3 GB free disk space and RAM. The pipeline compares all payload bytes and prints the two headers to exhibit the sole expected difference.

~~~sh
g++ -O3 -march=native replay.cpp -o replay
g++ -O3 -march=native census.cpp -o census
node templates.cjs 10 76 a.bin
node templates.cjs 10 77 b.bin
node -e "const f=require('fs'); console.log(['a.bin','b.bin'].map(p=>{const b=Buffer.alloc(32),i=f.openSync(p,'r');f.readSync(i,b,0,32,0);f.closeSync(i);return [...new Uint32Array(b.buffer,b.byteOffset,8)]}))"
cmp -i 32 a.bin b.bin
./replay a.bin
for k in $(seq 18 25); do
 n=$(RAW=1 node templates.cjs 10 "$k" raw.bin)
 a=$(./census "$n" 1024 <raw.bin)
 test "${a##*,}" = "$((171*k-1712))" || exit 1
 printf '%s %s\n' "$k" "$a"
done
~~~

~~~js
const [R,k,out]=[Number(process.argv[2]),Number(process.argv[3]),process.argv[4]];
const FULL=2**R,SM=FULL/2,WIDTH=FULL/2,STEP=WIDTH+1,BAND=R+2,S0=2*R+4,LEFT=S0+BAND-1;
const mod=(x,q)=>(x%q+q)%q;
function ng(a,b){const h=a.length,c=Array(h).fill(0);
 for(let i=0;i<h;i++)for(let j=0;j<h;j++)c[(i+j)%h]+=(i+j<h?1:-1)*a[i]*b[j];
 return c.map(x=>mod(x,SM));
}
function local(p){
 const h=2**(p-3);let y=1,F=[];
 for(let j=0;j<h;j++){F.push(y<2**(p-1)?1:-1);y=y*5%2**p;}
 const t=Array(h).fill(0);t[0]=1;t[1]=-1;
 const v=ng(t,F.map(x=>(1-x)/2));
 let a=Array(h).fill(0);a[0]=1;let s=a.slice();
 for(let j=0;j<=R*h;j++){
   a=ng(a,v);if(a.every(x=>!x))break;s=s.map((x,i)=>mod(x+a[i],SM));
   if(j===R*h)throw Error('non-nilpotent');
 }
 const F2=ng(t,s), test=ng(F,F2);
 if(test[0]!==2 || test.slice(1).some(x=>x))throw Error('conductor');
 return (i,j)=>{const l=mod(-i-j,2*h);return 2**(p-4)*(l<h?1:-1)*F2[l%h];};
}

const P=[()=>2,(i,j)=>(i+j)%2?-1:1,...Array.from({length:R-1},(_,i)=>local(i+4))];

function writeTemplate(k,out){
 const fs=require("fs");
 const m=k-3,U=[...Array(FULL-1)].map((_,i)=>({s:0,e:i+1,h:-1}));
 for(let e=R;e<=m;e++)U.push({s:0,e:0,h:e});
 const all=U.slice();
 for(let s=1;s<=k-2;s++)for(let e=0;e<2**Math.min(R-1,k-s-2);e++)all.push({s,e,h:-1});
 const f=y=>(y===-2?1:y>=-1&&y<=R-2?2**(y+1):0);
 const d=(x,j)=>{if(x.h>=0)return j>x.h?0:j===x.h?-1:1;if(j>=R)return 0;return x.e%(1<<j)?0:(x.e>>j)&1?-1:1;};
 const W=U.map(x=>Array.from({length:m+1},(_,j)=>d(x,j)));
 const cor=W.map(v=>Int32Array.from(W,w=>{
  let d=2*(v[m]+v[m-1]+w[m]+w[m-1]);
  for(let a=0;a<=m;a++)if(v[a])for(let y=-2;y<=R-2;y++){const b=m+y-a;if(b>=0&&b<=m)d+=f(y)*v[a]*w[b];}
  return d;
 }));
 const meta=(x,side)=>x.s?{site:side?m+1-x.s:x.s,kind:x.e}:x.h>=0?{site:side?m-x.h:x.h-R,kind:WIDTH}:{site:-99,kind:x.e};
 const A=all.map(x=>meta(x,0)), B=all.map(x=>meta(x,1));const bound=m-S0;
 const Q=FULL-1, high=i=>i>=Q&&i<U.length;
 const raw=(i,j)=>{const x=all[i],y=all[j],p=k-x.s-y.s;
 return (p>=2&&p<=R+2?2*P[p-2](x.e,y.e):0)+(i<U.length&&j<U.length?cor[i][j]:0);};
 const trans=(i,fn)=>{if(!high(i))return fn(i);let x=-fn(i);for(let a=1;a<=R&&i-a>=Q;a++)x-=(1<<(a-1))*fn(i-a);return x;};
 const at=(i,j)=>trans(i,u=>trans(j,v=>raw(u,v)))&Q;
 const ls=Array.from({length:k},()=>[]);
 for(let i=0;i<all.length;i++)ls[all[i].s].push(i);
 const pool=s=>Array.from({length:R+1},(_,j)=>ls[k-s-j-2]||[]).flat();
 for(let s=0;s<k;s++)ls[s].possible=pool(s);
 if(process.env.RAW){const ws=fs.openSync(out,"w");const N=all.length;for(let i=0;i<N;i++){const line=new Uint16Array(N),ss=all[i].s;for(const j of ls[ss].possible)line[j]=raw(i,j)&Q;if(!ss)for(const j of ls[0])line[j]=raw(i,j)&Q;fs.writeSync(ws,Buffer.from(line.buffer));}fs.closeSync(ws);console.log(N);return;}
 const pick=(M,g)=>M.map((x,i)=>i).filter(i=>g(M[i])).sort((a,b)=>M[a].site-M[b].site||M[a].kind-M[b].kind);
 const L=pick(B,x=>x.site<=LEFT),tail=pick(B,x=>x.site>bound+BAND),tailV=pick(B,x=>x.site>bound&&x.site<=bound+BAND);
 const caps=pick(A,x=>x.site<S0||x.site>bound),last=[...L,...tailV,...tail],lastSet=new Set(last);
 function check(i,allowed){
  const s=all[i].s;
  if(!s)for(const j of ls[0])if(!allowed.has(j)&&at(i,j))throw ['unit outside',k,i,j];
  for(const j of ls[s].possible)if(!allowed.has(j)&&at(i,j))throw ['conductor outside',k,i,j];
 }
 let stencil=null;
 for(let s=S0;s<=bound;s++){
   const rows=pick(A,x=>x.site===s),cols=pick(B,x=>x.site>=s&&x.site<=s+BAND),allow=new Set(cols);
   if(rows.length!==STEP||cols.length!==STEP*(BAND+1))throw ['dim',k,s,rows.length,cols.length];
   for(const i of rows)check(i,allow);
   if(!stencil)stencil=rows.map(i=>Uint16Array.from(cols,j=>at(i,j)));
   else for(let r=0;r<rows.length;r++)for(let c=0;c<cols.length;c++)if(stencil[r][c]!==at(rows[r],cols[c]))throw ['stencil',k,s,r,c];
 }
 const ws=fs.openSync(out,'w');
 const h=Uint32Array.from([R,L.length,tail.length,bound,STEP,STEP*(BAND+1),caps.length,last.length]);fs.writeSync(ws,Buffer.from(h.buffer));
 for(const row of stencil)fs.writeSync(ws,Buffer.from(row.buffer));
 for(const i of caps){check(i,lastSet);const row=Uint16Array.from(last,j=>at(i,j));fs.writeSync(ws,Buffer.from(row.buffer));}
 fs.closeSync(ws);console.log([...h]);
}
writeTemplate(k,out);
~~~

~~~cpp

#include <bits/stdc++.h>
using namespace std;
using W=uint16_t;
using Row=vector<W>;
using Mat=vector<Row>;
int q,mask,R;
inline void sub(Row& a,const Row& b,unsigned t,int start) {
 if(!t)return;
 W* p=a.data(); const W* s=b.data(); const int n=a.size();
 for(int j=start;j<n;j++)p[j]=W((unsigned(p[j])-t*unsigned(s[j]))&mask);
}
void scale(Row& a,unsigned t,int start) {
 for(int i=start;i<(int)a.size();i++)a[i]=W(unsigned(a[i])*t&mask);
}
int bind(Mat& rows,int col,int start,Row& pivot) {
 int id=-1,v=R;
 for(int i=0;i<(int)rows.size();i++){auto x=rows[i][col];if(!x)continue;int w=__builtin_ctz(x);
   if(w<v){id=i;v=w;if(v==0)break;}}
 if(id<0)return -1;
 pivot=move(rows[id]);
 if(id+1<(int)rows.size())rows[id]=move(rows.back());
 rows.pop_back();
 unsigned a=pivot[col]>>v,inv=1;for(int i=0;i<4;i++)inv*=2-a*inv;
 scale(pivot,unsigned(inv)&mask,start);
 for(auto& row:rows)sub(row,pivot,row[col]>>v,start);
 if(v){Row r=pivot;scale(r,q>>v,start);if(any_of(r.begin(),r.end(),[](W x){return x!=0;}))rows.push_back(move(r));}
 return v;
}
Mat canon(Mat rows,int len){
 Mat out;out.reserve(len);
 for(int j=0;j<len&&!rows.empty();j++){Row a;int v=bind(rows,j,j,a);if(v<0)continue;
  if(v<R)for(auto& row:out)sub(row,a,row[j]>>v,j);
  out.push_back(move(a));
 }
 return out;
}
int main(int argc,char**argv){
 if(argc<2)return 1;
 ifstream f(argv[1],ios::binary); uint32_t h[8]; f.read((char*)h,sizeof(h)); if(!f)return 2;
 R=h[0];q=1<<R;mask=q-1;
 int lsize=h[1],tail=h[2],finish=h[3],step=(1<<(R-1))+1,BAND=R+2,S0=2*R+4,LEFT=S0+BAND-1;
 int dead=lsize-BAND*step,L=lsize-dead,total=lsize+BAND*step+tail;
 auto read=[&](int hh,int ww){Mat a(hh,Row(ww));for(auto &r:a)f.read((char*)r.data(),ww*sizeof(W));if(!f)throw runtime_error("read");return a;};
 Mat stencil=read(h[4],h[5]);if(h[4]!=step||h[5]!=step*(BAND+1)||h[7]!=total)return 3;
 Mat cap=read(h[6],h[7]),rows,prev;
 long long weight=0, previousWeight=0;
 for(int s=S0;s<=finish;s++){
  int nmove=(s<=LEFT?s-S0:BAND)*step,oldLen=L+nmove,newLen=oldLen+step;
  for(auto& row:rows)row.resize(newLen);
  for(const auto& a:stencil){
   Row b(newLen);
   for(int j=0;j<=BAND;j++){
    int ss=s+j,dest=ss<=LEFT?L-(LEFT+1-ss)*step:oldLen-(s+BAND-ss)*step;
    copy_n(a.data()+j*step,step,b.data()+dest);
   }
   rows.push_back(move(b));
  }
  if(s>=LEFT+1){
   for(int j=0;j<step;j++){Row x;int v=bind(rows,L+j,0,x);if(v>=0)weight+=R-v;}
   for(auto& row:rows)row.erase(row.begin()+L,row.begin()+L+step);
   newLen-=step;
  }
  rows=canon(move(rows),newLen);
  bool eq=s>=LEFT+1&&rows==prev;
  cout<<"state "<<s<<" "<<weight<<" "<<rows.size()<<" "<<eq<<endl;
  if(eq){weight+=(finish-s)*(weight-previousWeight);break;}
  previousWeight=weight;
  if(s>=LEFT+1)prev=rows;
 }
 for(auto& row:rows){Row b(total);copy(row.begin(),row.end(),b.begin()+dead);row=move(b);}
 for(auto& row:cap)rows.push_back(move(row));
 auto ret=weight;
 for(int col=0;col<total&&!rows.empty();col++){
  int id=-1,v=R;
  for(int i=0;i<(int)rows.size();++i){auto x=rows[i][col];if(x){int w=__builtin_ctz(x);if(w<v){v=w;id=i;if(!v)break;}}}
  if(id<0)continue;
  Row p=move(rows[id]);if(id+1<(int)rows.size())rows[id]=move(rows.back());rows.pop_back();
  unsigned a=p[col]>>v,inv=1;for(int i=0;i<4;i++)inv*=2-a*inv;
  scale(p,inv&mask,col);ret+=R-v;
  vector<pair<int,int>> ranges;
  for(int j=col+1;j<total;j+=64){
   const int end=min(total,j+64);
   if(any_of(p.begin()+j,p.begin()+end,[](W x){return x!=0;})){
     if(!ranges.empty()&&ranges.back().second==j)ranges.back().second=end;
     else ranges.emplace_back(j,end);
   }
  }
  for(auto& row:rows){unsigned w=row[col]>>v;if(!w)continue;row[col]=0;for(auto [b,e]:ranges)for(int j=b;j<e;j++)row[j]=W((row[j]-w*p[j])&mask);}
  if(v){scale(p,q>>v,col);if(any_of(p.begin()+col+1,p.end(),[](W x){return x!=0;}))rows.push_back(move(p));}
  if(col%1000==0)cerr<<"cap "<<col<<" "<<ret<<endl;
 }
 cout<<"result "<<ret<<endl;
}
~~~

~~~cpp
// Exact finite Smith census over Z/(2^R): unit pivots, then divide the even remainder.
// Input is a row-major square matrix in native-endian uint16_t.
// Output counts from valuation zero to R-1. Pivots are normalized modulo the current q.
#include <bits/stdc++.h>
using namespace std;
int main(int ac,char **av){
 if(ac!=3){cerr<<"usage: valuation_pivots DIM POWER_OF_TWO < row-major-uint16\n";return 2;}
 int n=stoi(av[1]),Q=stoi(av[2]);
 if(n<1||Q<2||Q>16384||(Q&(Q-1)))return 3;
 vector<uint16_t> buffer(size_t(n)*n);
 if(fread(buffer.data(),sizeof(uint16_t),buffer.size(),stdin)!=buffer.size())return 24;
 vector<uint16_t*> A(n);
 for(int i=0;i<n;i++)A[i]=buffer.data()+size_t(i)*n;
 int idx=0;
 for(int q=Q;q>=2;q/=2){
  int num=0;
  while(idx<n){
   int u=-1,v=-1;
   for(int i=idx;i<n && u<0;i++){
    const auto* row=A[i];
    for(int j=idx;j<n;j++)if(row[j]&1){u=i;v=j;break;}
   }
   if(u<0)break;
   swap(A[u],A[idx]);
   if(v!=idx)for(int i=idx;i<n;i++)swap(A[i][v],A[i][idx]);
   uint16_t* __restrict p=A[idx];int inv=1;
   while((inv*p[idx] & (q-1))!=1)inv+=2;
   vector<pair<int,int>> ranges;
   for(int j=idx+1;j<n;j+=64){
    const int end=min(n,j+64); bool active=false;
    for(int t=j;t<end;t++)if(p[t]){active=true;break;}
    if(active){
     if(!ranges.empty()&&ranges.back().second==j)ranges.back().second=end;
     else ranges.emplace_back(j,end);
    }
   }
   for(int i=idx+1;i<n;i++){
    uint16_t* __restrict row=A[i];int w=(inv*row[idx])&(q-1);
    if(!w)continue;
    for(auto [a,b]:ranges)
     for(int j=a;j<b;j++)row[j]=(row[j]-w*p[j])&(q-1);
    row[idx]=0;
   }
   idx++;num++;
  }
  if(q!=Q)cout<<',';
  cout<<num;
  for(int i=idx;i<n;i++)for(int j=idx;j<n;j++)A[i][j]>>=1;
 }
 cout<<'\n';
}
~~~
