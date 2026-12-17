# Named Frobenius power counts modulo a prime square

The [mod-prime residue reduction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8ec17fcf16dc91aa30c8f9c3a651daaa09676fe5/research/erh-named-cycle-power-bank-modular-rank-residue-reduction.md) only keeps fixed points of a prime subgroup. For the next digit, use the disjoint p-cycle subgroup instead of the full wreath subgroup. All surviving nonfixed orbits have size p, and their stabilizers can tie **at most two blocks**. This gives a full-row formula modulo p² for every S_n and A_n. In particular, for n≥4 their named banks have exactly one 2-adic invariant factor of valuation one if n≡3 mod 4, and none otherwise. This is in addition to the single unit factor; it is not an assertion about higher valuations.

## Full-row orbit formula

Encode the output cycle type of g^d by the monomial x₁^m₁ x₂^m₂ ⋯, and multiply it by ε if the **source** g is odd, working in Z[x₁,x₂,…,ε]/(ε²−1). Denote the sum of these decorated monomials over a specified permutation group H by F_(H,d). Evaluation at ε=1 gives the symmetric rows; extraction of the constant coefficient in the basis 1,ε gives the alternating rows. Let n=mp+r, 0≤r<p, and put M=F_(C_p,d), U=F_(S_r,d), V=F_(S_(r+p),d), W=F_(C_p wr S_2,d), using the natural actions on p,r,r+p,2p points. Then the whole S_n decorated row is

    U M^m
    + m M^(m−1)(V−UM)
    + (p−1) binom(m,2) U M^(m−2)(W−M²)           mod p²,

omitting the two corrections when m<1 and m<2 respectively. The dependence on the large degree is compressed to the elementary factor M and its powers.

To prove it take P=C_p^m, with one independent rotation on each p-block. The polynomial weight is conjugation-invariant. An orbit of size divisible by p² gives zero; an orbit of size p consists of points whose stabilizer is one particular hyperplane H<P. Thus retain the fixed points of P once and add C_(S_n)(H) minus C_(S_n)(P) for each hyperplane. If the defining linear form of H has support ≥3, each pair of coordinate projections is surjective and each individual one is nontrivial. The p-blocks remain transitive nonisomorphic H-sets (their point stabilizers differ), so their centralizer remains the same. Support one releases those p points to join the r fixed points, contributing V. Support two has p−1 slopes per pair; the two p-blocks become isomorphic transitive H-sets and can swap, with centralizer the wreath product (a different slope is just a relabeling inside a block). Other blocks stay independent. This gives the formula including the subtraction on each hyperplane. Source parity is respected even if the acting subgroup contains odd permutations.

## The first nonunit Smith digit at 2

Put p=2 and first take m≥4. For even d, M=x₁²(1+ε). Its j-th power for j≥1 is divisible by 2^(j−1). The wreath sum at even d is even coefficientwise: the even sources are the identity and three double transpositions, all powering to identity; the odd sources occur in two pairs of the same type (two transpositions, two 4-cycles). Hence all three terms vanish modulo four, including the support-two term, whose M^(m−2) and W−M² are both even.

For odd d, M=x₁²+ε x₂ and W is independent of d because odd power preserves all its cycle types. If r=0, V is independent of d too. If r=1, V is the S₃ row and varies only when 3|d: the two 3-cycles become fixed, so the difference is exactly

    2m M^(m−1)(x₃−x₁³).

If m is even this difference vanishes modulo four. If m is odd, after dividing by two it has a nonzero coefficient in the sector containing an x₃, even after source-even extraction (choose the all-identity term of M^(m−1)). The common unit row reduces modulo two to a polynomial without x₃, since one may choose an odd d divisible by three. Thus the difference supplies precisely one additional valuation-one pivot. The resulting criterion is n≡3 mod 4. For n=4,5,6,7 a direct conjugacy-type calculation gives valuation-one counts (0,0,0,1) for both families; an exact replay is below. This completes the asserted range n≥4.

```js
const counts=(N,p,k,A=false)=>{
const mod=BigInt(p)**BigInt(k),gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a*b/gcd(a,b);
function* part(n,m=1,v=[]){if(!n){yield v;return;}for(let j=m;j<=n;j++)yield* part(n-j,j,[...v,j]);}
const v=x=>{let i=0;if(!x)return k;while(x%BigInt(p)===0n){i++;x/=BigInt(p)}return i};
const inv=(a,m)=>{let s=1n,t=0n,b=m;while(b){let q=a/b;[a,b]=[b,a-q*b];[s,t]=[t,s-q*t]}return (s%m+m)%m};
const norm=(x,m)=>(x%m+m)%m;let out=[];
for(let n=0;n<=N;n++){
 const F=Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n),P=[...part(n)].filter(x=>!A||(n-x.length)%2===0),D=[...new Set(P.map(v=>v.reduce(lcm,1)))].sort((a,b)=>a-b), idx=new Map(P.map((v,i)=>[v.join(","),i]));
 let M=D.map(d=>{let row=P.map(()=>0n);for(let v of P){let z=1n,st=0,prev=-1,t=[];for(let j of v){if(j!==prev)st=0;prev=j;z*=BigInt(j*++st);let h=gcd(j,d);for(let i=0;i<h;i++)t.push(j/h)}row[idx.get(t.sort((a,b)=>a-b).join(","))]+=F/z}return row.map(x=>x%mod)});
 let r=0,o=Array(k).fill(0);while(r<M.length){let bi=-1,bj=-1,bv=k;
 for(let i=r;i<M.length;i++){for(let j=r;j<P.length;j++){let t=v(M[i][j]);if(t<bv){bi=i;bj=j;bv=t;if(!t)break;}}if(!bv)break;}
 if(bv===k)break;[M[bi],M[r]]=[M[r],M[bi]];for(let i=r;i<M.length;i++)[M[i][bj],M[i][r]]=[M[i][r],M[i][bj]];
 let pp=BigInt(p)**BigInt(bv),ip=inv(M[r][r]/pp,mod/pp);for(let i=r+1;i<M.length;i++){let x=M[i][r]/pp*ip%(mod/pp);if(!x)continue;for(let j=r;j<P.length;j++)M[i][j]=norm(M[i][j]-x*M[r][j],mod);}
 o[bv]++;r++;}
 out.push([n,o]);}
 return out;
};
for(const alt of [false,true]){
 const rows=counts(18,2,2,alt);
 for(const [n,vs] of rows)if(n>=4&&(vs[0]!==1||vs[1]!==+(n%4===3)))throw Error([alt,n,vs]);
}
```

The [CRT/Smith observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/power-incidence-order-shadow-and-named-cycle-types.md) separates rational rank from modular visibility. Here the first nonunit digit is supplied by a named 3-cycle mark; the mod-two bank alone does not identify it. The next stage would retain stabilizer codimension at most two for mod p³ and classify the resulting linked blocks. This is a finite count result, not a statement about Hecke zeros.
