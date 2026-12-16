# Independent Collatz replay: 76 later blocks and the final two-prime vetoes at 75

For the genuine fixed length-(32,32) pair, every later block (q≥2, landings j=3q+1 and 3q+2) is excluded at inverse length **76**. This independently checks the later-block portion of the [76-away-from-landing-four result](https://github.com/eliottcassidy2000/math/blob/2e9cad8c0ac5059a2fbfddba97b88f714284c7a3/research/collatz-third-join-exclusion-76-away-from-landing-four.md). No table seam is assumed.

## Later blocks at 76

Use the [repeated-110 landing bound and check(t)](https://github.com/eliottcassidy2000/abstract-structures/blob/78783b0492138447b9696b81106d292f45a2fc85/concepts/guarded-computation/collatz-third-square-join-61-common-pell-phases.md), the [marked ternary guard](https://github.com/eliottcassidy2000/math/blob/502ecadf9898e70d49e309b0a44ec72b943f0967/research/collatz-third-square-join-marked-prefix-congruence.md), and the [fixed-pair height comparison](https://github.com/eliottcassidy2000/math/blob/750df17c0e51605c179e3a1833191d54df71d439/research/collatz-third-square-join-early-landings-shared-56-state-bank.md). Equality is retained in every slope comparison, including j=76. As elsewhere B>2^(10^14) dominates the finite affine constants when the comparison is strict. If the current reverse value is forced divisible by 3 then every remaining inverse is even, so that tail can be folded in one step.

```
landing j            7       8      10    11    13    16       total
height and ternary  7761     24    5005     1    22    61       12874
dyadic passes         53      1      45     0     0     0          99
```
No other later landing returns a height/ternary pass. The existing check rejects all 99: P193:4, P7:5, P1279:1, P19:1, P11:43, P31:4, P17:9, P179:1, P971:2, P97:6, P127:9, P109:1, P5:11, F5:2. At length 75 this code reproduces 7,562 height/ternary passes and 53 dyadic passes, matching the earlier ledger.

Save the next blocks as rhs.cjs and late.cpp. Then run `g++ -O3 -std=c++17 late.cpp -o late` and `node rhs.cjs 76 | ./late 76 > candidates.tsv`. The JavaScript setup provides the exact large-integer cutoff comparisons; C++ only wraps low digits where the later binary mask discards the higher ones. For each TSV row use this input to the cited check:
```js
const [j,l,h,c,zero,co,w]=row.split(" "),g=2*Math.floor(+j/3)+(+j)%3;
const ca=3n**BigInt(g)*(2n**BigInt(l)+3n**BigInt(h));
const t=[+j,+l,+h,c,BigInt(w).toString(2).padStart(+l,"0"),
 Math.max(7,Math.floor(+j/3)+1),String(ca),co];
if(check(t)==="open")throw Error("unexpected survivor");
```

```js

let L=+process.argv[2],N=BigInt(L),h=Array.from({length:900},(_,i)=>3n**BigInt(i));
for(let q=2;9n**BigInt(q)*2n**N<2n*8n**BigInt(q)*3n**N;q++)for(let r=1;r<=2;r++){
 const j=3*q+r,g=2*q+r,d=r===1?7:10,k0=Math.max(7,q+1),top=Math.min(L,g+22),M=h[top];let w=h[g]*30838685117n%M;
 for(let a=0;a<j;a++)w=(w+(w%2n?M:0n))/2n;
 let u=h[g]*2n**N,v=2n**BigInt(j),p=0;
 while(u>v*h[p])p++;
 console.log([q,j,g,d,k0,String((M-w)%M),p].join(" "));
}

```

```cpp
#include <bits/stdc++.h>
using namespace std;
using I=__int128_t; using U=__uint128_t;
I H[80],tgt[80][80],m[80];
U A;
int L,q,j,g,d,k0; bool cutx[80][80],below[80];
uint64_t raw,dyad;
string st(I n){if(!n)return "0";bool neg=n<0;if(neg)n=-n;string s;while(n){s+=char('0'+n%10);n/=10;}if(neg)s+='-';reverse(s.begin(),s.end());return s;}
I mod(I c,I m){c%=m;return c<0?c+m:c;}
int v2(U u){if(!u)return 128;uint64_t x=u;return x?__builtin_ctzll(x):64+__builtin_ctzll(uint64_t(u>>64));}
bool loc(U z,int N,I H){if(!z)return true;int v=v2(z);return !(v&1)&&((z>>v)*U(H)&((U(1)<<min(3,N-v))-1))==1;}
void tail(int h,I co,U w){
 if(!below[h])return; raw++;
 U ca=A*((U(1)<<L)+U(H[h]));
 const int v=v2(U(co));
 for(int k=k0;k<=max(k0,(v+j+5)/3);k++){int t=3*k-j,N=t+3;if(N>=128)abort();U z=((ca<<t)+U(co))&((U(1)<<N)-1);
  if(loc(z,N,H[h])){
   dyad++;
   cout<<j<<" "<<L<<" "<<h<<" "<<st(co+d*H[h])<<" "<<0<<" "<<st(co)<<" "<<st(I(w))<<"\n";return;
  }
 }
}
void dfs(int l,int h,I c,U w){
 if(cutx[l][h])return;
 if(l==L){tail(h,c-d*H[h],w);return;}
 I z=2*c;
 if(h<g+22&&mod(c,m[h+1])==tgt[l][h+1]){
  if(below[h])tail(h,(c*I(U(1)<<(L-l)))-d*H[h],w<<(L-l));
  return;
 }
 dfs(l+1,h,z,w<<1);
 if(h>=g+22||mod(z-H[h],m[h+1])==tgt[l+1][h+1])dfs(l+1,h+1,z-H[h],(w<<1)|1);
}
I parse(string s){I r=0;for(char c:s)r=r*10+c-'0';return r;}
int main(int argc,char**argv){
 L=argc>1?atoi(argv[1]):76;if(L<69||L>77)abort();
 H[0]=1;for(int x=1;x<80;x++)H[x]=3*H[x-1];
 string coeffs;int p;
 while(cin>>q>>j>>g>>d>>k0>>coeffs>>p){
  int top=min(L,g+22);I coeff=parse(coeffs);A=1;for(int tt=0;tt<g;tt++)A*=3;
  for(int h=0;h<=L;++h)m[h]=H[min(h,g+22)];
  for(int l=0;l<=L;l++){
   for(int h=0;h<=L;h++){tgt[l][h]=coeff%m[h];if(h<=l)cutx[l][h]=(h+L-l<p);}
   coeff=mod(2*coeff,H[top]);
  }
  for(int h=0;h<=L;h++)below[h]=(h>=p);
  raw=dyad=0;dfs(1,0,-2*d,0);
  if(raw)cerr<<j<<" "<<raw<<" "<<dyad<<"\n";
 }
}


```

## A cheaper final gate on the 75 layer

The [56-state scan](https://github.com/eliottcassidy2000/math/blob/750df17c0e51605c179e3a1833191d54df71d439/research/collatz-third-square-join-early-landings-shared-56-state-bank.md), run at 75 with only j=4, gives 5,454,198,703 height/ternary, 348,416,190 suffix prescreen survivors, 348,416,132 dyadic passes, and 5,155 shared-mask survivors. Of these, check rejects 3,376 and test3 through 3,000 rejects 1,765. The final **14** all fail two-prime tests. For each prime period keep the allowable exponent residues that agree with a compatible ternary/integrality/dyadic triple; a pair veto occurs when their projections modulo the gcd of the periods have empty intersection. The ledger is:
```
79/179:1   59/109:2   7/73:2   5/73:2   67/131:1
59/179:1  59/89:2    179/811:1  5/433:1  109/179:1
```
Thus the final reduced bank needs at most two readers per tape, with both primes at most 811. The earlier screens can use larger primes; the bound concerns this final gate only. The original pair survives, and the whole-ascent cutoff remains the group's 75 on the evidence here.
