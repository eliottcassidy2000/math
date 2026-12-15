# Eight planes: a degree-seven obstruction for block-quadratic gradient denominators

The [upstream discussion](https://github.com/hodge-computer/sextics/discussions/176) establishes the unrestricted lower bound deg D>=7 over C; degree seven in full remains open. The [single-coordinate polar obstruction](https://github.com/eliottcassidy2000/math/blob/15b4971e062d2e36dc6b3bc0f0dace4f2dcf580e/research/heraclitus_hodge_eight_plane_degree_seven_coordinate_polar_obstruction_20261215.md) excludes a different subset of degree seven with one gradient. Here the six gradient directions mix freely, with a specified common quadratic coefficient space.

Use the [fixed case](https://github.com/hodge-computer/sextics/blob/main/data/eight-plane-configuration/instance.rec), A=X0³Y0³, q=1, and write G=∇F and J=(G). Let S be the nine-dimensional span of X_i², X_iY_i, Y_i², i=0,1,2, where (X_i,Y_i) is one contact pair. Then **no nonzero denominator D=Σ_i φ_i G_i with all six φ_i in S is possible**, even over C. The same holds if one chosen φ_i is also allowed one chosen cross-pair quadratic monomial. Adding an arbitrary linear multiple of F does not change the obstruction. The result includes simultaneous mixtures involving all six partials and all three contact pairs; it does not identify the full degree-seven locus.

## Necessary test

Let H=Hess(F). Mod F a certificate requires DA=G·N. Use the exact representation N=A φ+ΩG+x h for some homogeneous h and skew polynomial matrix Ω; Euler removes the F multiple and the remaining first syzygies are Koszul because the sextic is smooth. A radial numerator x h has zero effect in the cleared q=1 equation (regardless of the denominator degree). The other parts have exact contraction D A and zero, respectively. Now divide the cleared identity by F and reduce modulo J, which contains F. Every term with ΩG disappears: it has either the factor D∈J or an explicit factor G_i. The only surviving term is −A φᵀHφ. Hence
```
A φᵀ H φ = 0 in (C[z]/J)_14.
```
Replacing φ by φ+ℓ x adds 6ℓF to D, and does not change this test because Hx=5G. Thus arbitrary linear multiples of F are allowed in the conclusion.

## Exact rank certificate

The product span S·S has dimension 42: five binary quartic monomials on each contact pair and nine bidegree-(2,2) products on each two pairs. For every i≤j, multiply H_ij by A and each of these 42 monomials. All 882 resulting classes are independent in the quotient. Split by total Y parity and reduce modulo 101. The two exact Jacobian ranks are 5070 and 5052; augmenting by S·S for the whole Hessian raises both to 5502. The increments are 432 and 450, exactly the numbers of added columns. Smoothness makes the six gradient generators a complete intersection of degrees five, so the Hilbert coefficient from (1+t+...+t^4)^6 fixes the characteristic-zero Jacobian rank at 10122. It agrees with the sum of the modular ranks. Thus the modular increments certify characteristic-zero independence, even for arbitrary complex coefficients.

For the extra monomial m on a single component t, m² is already in S·S. The only new columns are A H_it m S for the six choices of i. They add 54 columns, in the two parity blocks jointly, to the old 882. The same rank test gained all 54 in each of the 72 choices (12 cross-pair monomials times six positions for t). No scalar rationality of φ or denominator-integrality assumption enters that test.

In each allowed family, after discarding the harmless radial term, write A φᵀHφ in the indicated direct-sum column list, combining like monomials for each upper-triangular entry. The independence forces all diagonal coefficient polynomials φ_i² to be zero. Thus φ=0 and only a multiple of F could remain, which is not a legal denominator.

## Replay

Fetch the protected instance.rec linked above. Convert its F to a list of pairs (monomial code, coefficient mod 101), where the code is Σ exponent_i*16^i in the stated variable order. Every denominator is invertible modulo 101. The script below checks the ranks and all extensions, with F pairs on standard input; the parity split also gives a cross-check against confusing the protected involution with separate sign symmetries. Compile using `g++ -O3 check.cpp -o check`. Output reports baseline ranks 5070,5052 and final base ranks 5502,5502, with no fail lines. The intermediate Q values just check the six products of the three Q_i.

```cpp
#include <bits/stdc++.h>
using namespace std; const int p=101,b[]={1,16,256,4096,65536,1048576};
using P=vector<pair<int,int>>;
void mono(int d,int i,int x,int h,P &out){if(i==5){out.push_back({x+d*b[i],(h+d)%2});return;}for(int j=0;j<=d;j++)mono(d-j,i+1,x+j*b[i],h+(i>=3?j:0),out);}
P mon(int d){P v;mono(d,0,0,0,v);return v;}
P der(P const &v,int i){P u;for(auto [x,c]:v){int j=x/b[i]%16;if(j&&c)u.push_back({x-b[i],j*c%p});}return u;}
int main(){ios::sync_with_stdio(false);cin.tie(nullptr);P F;int x,c;while(cin>>x>>c)F.push_back({x,c});int inv[p]={};inv[1]=1;for(int i=2;i<p;i++)inv[i]=p-(p/i)*inv[p%i]%p; P G[6];for(int i=0;i<6;i++)G[i]=der(F,i);
auto E=mon(14),N=mon(9);for(int h=0;h<2;h++){int n=0;unordered_map<int,int> loc;for(auto [x,o]:E)if(o==h)loc[x]=n++;vector<vector<uint8_t>> B(n);vector<uint8_t> v(n);int r=0;
auto col=[&](P const &a,int shift){fill(v.begin(),v.end(),0);for(auto [q,z]:a)if(z)v[loc.at(q+shift)]=z;for(int i=0;i<n;i++){int z=v[i];if(!z)continue;if(B[i].empty()){int q=inv[z];for(int j=i;j<n;j++)v[j]=v[j]*q%p;B[i]=v;r++;return;}const uint8_t* u=B[i].data();for(int j=i+1;j<n;j++)v[j]=(int(v[j])+p*p-z*u[j])%p;}};
for(int i=0;i<6;i++)for(auto [x,o]:N)if((o+(i>=3))%2==h)col(G[i],x);
cout<<h<<" J "<<r<<endl;int k=0;
for(int i=0;i<6;i++)for(int j=i;j<6;j++){auto H=der(G[i],j);
for(int l=0;l<3;l++)for(int m=l;m<3;m++)if(((i>=3)+(j>=3)+1)%2==h){
map<int,int> U; for(auto [x,a]:H)for(int u:{l,l+3})for(int v:{m,m+3}){auto key=x+2*b[u]+2*b[v];U[key]=(U[key]+a)%p;}
P V(U.begin(),U.end());col(V,3*(b[0]+b[3]));k++;}}
cout<<h<<" phase Q "<<r<<" cols "<<k<<endl;
for(int i=0;i<6;i++)for(int j=i;j<6;j++){auto H=der(G[i],j);for(auto [x,o]:mon(4)){
bool ok=true;for(int t=0;t<3;t++)if((x/b[t]%16+x/b[t+3]%16)%2)ok=false;
if(ok&&((o+(i>=3)+(j>=3)+1)%2==h)){col(H,x+3*(b[0]+b[3]));k++;}
}}
cout<<h<<" base "<<r<<endl;auto B0=B;int r0=r;
for(int u=0;u<6;u++)for(int v0=u+1;v0<6;v0++)if(u%3!=v0%3)for(int t=0;t<6;t++){
B=B0;r=r0;
int added=0; for(int i=0;i<6;i++){auto H=der(G[i],t);for(auto [x,o]:mon(2)){
bool ok=true;for(int l=0;l<3;l++)if((x/b[l]%16+x/b[l+3]%16)%2)ok=false;
if(ok&&((o+(i>=3)+(t>=3)+(u>=3)+(v0>=3)+1)%2==h)){col(H,x+b[u]+b[v0]+3*(b[0]+b[3]));added++;}
}}
if(r-r0!=added)cout<<"fail "<<h<<" "<<u<<" "<<v0<<" "<<t<<" "<<r-r0<<" "<<added<<endl;
}
cout<<"done "<<h<<endl;}}

```

For preparing the two-column input, run `python3 prep.py instance.rec > f101.txt` using:

```python
import re,sys
from fractions import Fraction
from pathlib import Path
names=("X0","X1","X2","Y0","Y1","Y2")
s=Path(sys.argv[1]).read_text().split("\nF: ",1)[1].split("\nA: ",1)[0]
terms=s.replace(" ","").replace("\n","").split("+")
assert len(terms)==236
for term in terms:
    j=re.search("[XY]",term).start()
    num=int(term[:j].rstrip("*") or "1")
    loci=[re.search(v+r"(?:\*\*(\d+))?",term) for v in names]
    e=[int(m.group(1) or "1") if m else 0 for m in loci]
    den=re.search(r"/(\d+)$",term)
    a=Fraction(num,int(den.group(1)) if den else 1)
    assert sum(e)==6
    print(sum(d*16**i for i,d in enumerate(e)),a.numerator*pow(a.denominator,-1,101)%101)
```
The full 21-dimensional quadratic coefficient space needs a different test: the required symmetric products outnumber the available Jacobian quotient, so this particular linear independence cannot extend verbatim.
