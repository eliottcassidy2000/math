# Six marked Rule 30 clones cover every odd Collatz cylinder

**PROVED; finite-exact seed and bank optimality.** Let T_N be the
actual single-seed, one-vertex-at-a-time Rule 30 tournament, with
vertices 0,…,N−1. Allow the transitive cloning of **any** marked
vertex v, not just the newest one. Six pairs (N,v), all with N≤11,
suffice: for every b≥1 their Hamilton-path counts, at clone widths
m≥b, attain every odd residue modulo 2^b. One may take arbitrarily
late widths in each prescribed cylinder. Among these actual
marked seeds, maximum seed order 11 is necessary; restricted to
orders at most 11, six clone families are necessary. At orders
at most 10 the exact omitted tail class is 23 mod 32 for every
b≥5.

By the shortcut Collatz parity-vector bijection, the counts
therefore realize every finite parity word that begins odd.
The claim is dyadic coverage of a sparse set of integer counts,
not coverage of all odd integers by their actual values,
a result about stopping times, or Chan–Pak completeness.

## Same physical graph, different marked vertex

[Euclid's clone-ear construction](euclid_rule30_clone_ear_dyadic_cylinders_20261211.md)
replaces the newest vertex of an actual Rule 30 stage by a
transitive block. [Heraclitus’s twenty-cut atlas](heraclitus_rule30_clone_ear_twenty_cut_dyadic_atlas_20261211.md)
uses this same newest-vertex restriction and reaches 13/16 of the
odd classes. Here replace a chosen older vertex v by m transitive
copies with exactly its old arcs to other vertices. The remaining
vertices and all their arcs stay unchanged; this is not another
Rule 30 stage or a reorientation. Vertex 0 is a universal source,
so it can be deleted from every non-source clone construction
without changing its Hamilton count. If the mark is the source
itself, cloning it leaves the original count constant. The stated
minimal seed orders count that original source in T_N.

For an old-vertex order, every backward adjacency must be repaired
by an occupied clone gap. Optional endpoint gaps are also allowed
if the corresponding arc to the mark exists. Count each selection
of k nonempty gaps once; denote its count by c_k. The m labeled
clones fill these k ordered gaps in k! S(m,k) assignments, with
one ordering inside each gap because their block is transitive.
Thus H(m)=∑ c_k k! S(m,k)=∑ A_j j^m for m≥1. In the replay
the c_k are computed by subset DP: an ordinary forward arc
and an eligible occupied gap are separate transitions, allowed
simultaneously when both tests hold. Literal Hamilton path DP
on cloned tournaments independently checks widths 1 through 4.

## Six exact dyadic lanes

For m≥b discard the even exponential bases modulo 2^b.
In the table G(m) denotes the odd-base part of H(m).
The two right columns give entire dyadic balls in the even
and odd width lanes, respectively.

| (N,v) | G(m) | even widths | odd widths |
|---|---|---|---|
| (7,3) | −13+10·3^m | 13 mod 16 | 1 mod 16 |
| (8,4) | −21+20·3^m | 31 mod 32 | 7 mod 32 |
| (9,3) | −117+206·3^m | 9 mod 16 | 5 mod 16 |
| (10,4) | −7+358·3^m | 15 mod 16 | 11 mod 16 |
| (10,5) | −51+374·3^m | 3 mod 16 | 15 mod 16 |
| (11,1) | −13+1020·3^m+240·5^m | 31 mod 32 | 23 mod 32 |

For a lane write m=r+2u. Every odd j has j²≡1 mod 8.
Let w be the minimum 2-adic valuation of A_j j^r(j²−1)
over nonconstant odd bases. For u≠u', the divided difference
of G(r+2u) is congruent to L_r=∑ A_j j^r(j²−1) modulo
2^(w+2). Indeed the k≥2 binomial terms in the quotient
have one extra factor of valuation at least
3(k−1)−v₂(k)≥2, and the factor from the smaller exponent
is 1 modulo 8. In this table both lanes have v₂(L_r)=w,
which is 4 for mod 16 and 5 for mod 32. Therefore the scaled
map (G(r+2u)−G(r))/2^w is an isometry on integral
differences and permutes each finite residue ring, giving
exactly the listed balls. Its periods in u allow arbitrarily
late widths. Below modulus 32 reduce these same balls.
The union at modulus 32 is all sixteen odd classes.

## The two finite lower bounds

There are 66 marked families at orders 1 through 11 including
the source marks. The complete modulo-32 tail image for each
is read off by trying m=0,…,7 in its odd-base part:
every odd base has order dividing 8 modulo 32. These values
are all realized at widths at least 5. Orders ≤10 omit 23
modulo 32 and no other class. The table shows that every
other class is saturated at every higher dyadic precision
using orders ≤10; hence the same exact omission holds
for b≥5, not just at b=5.

A set-cover DP on the sixteen mod-32 classes, processing the
66 masks once each, computes minimal bank size 6. This
is a lower bound on any all-precision bank with orders ≤11;
the same six families in the table attain it with the
all-precision lifts. It is not a lower bound for arbitrary
tournaments, larger seeds, or multiple marked vertices.

## Archive and scope

[S152](../../00-navigation/S152.md) attaches an ear at an actual
cut, not just an integer count; keeping a mark inside the old
stage is the change that closes the residue gap. [S73](../../00-navigation/S73.md)
retains literal clock phase; here the read is the shortcut parity
word, not the first-hit clock. [S145](../../00-navigation/S145.md)
tracks information retained by rooted attachment coordinates,
and [S244](../../00-navigation/S244.md) contrasts endpoint
certificates with actual spectrum coverage. The affine
parity-vector read is the classical one in
[Lagarias §2, equations (2.3)–(2.6)](https://web.williams.edu/Mathematics/sjmiller/public_html/355Sp24/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf#page=5):
raising the start by 2^b preserves the first b choices and
flips the next, since its difference after b fixed branches is
an odd power of 3. This suffices for the parity bijection and
does not transfer a convergence result. Compare the different
ternary distribution and first-passage target in [Tao §1.4](https://arxiv.org/pdf/1909.03562#page=9).

Replay: all 66 seed/mark families, the sixteen-class set cover,
and 24 independently assembled literal clones. For n≤9 old
vertices after deletion, the integer states and transformed
coefficients fit exactly in double precision: a crude total
bound is n! times the number of gap choices times the largest
binomial expansion sum, at most n!·4^(n+1) < 2^53.

```js
const v2=x=>x===0?32:31-Math.clz32(x&-x);
function pow(a,n){let s=1;for(;n;n>>=1,a=Math.imul(a,a))if(n&1)s=Math.imul(s,a);return s;}
const fac=(a,b)=>b<0||b>a?0:b===0?1:fac(a-1,b-1)+fac(a-1,b);
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k};
function form(M,cut){
 const old=Array.from({length:M.length},(_,i)=>i).filter(i=>i!==0&&i!==cut),n=old.length;
 if(!n)return [0,1];
 const bits=old.map(i=>old.reduce((m,j,k)=>m|(((M[i]>>j)&1)<<k),0));
 let O=0;for(let i=0;i<n;i++)O|=((M[cut]>>old[i])&1)<<i;
 const B=(1<<n)-1,I=B^O,K=1+Math.min(pop(O),pop(I)),L=K+1;
 const Z=new Float64Array((1<<n)*n*L);
 for(let i=0;i<n;i++){const p=((1<<i)*n+i)*L;Z[p]=1;if(O>>i&1)Z[p+1]=1;}
 for(let s=1;s<B;s++)for(let u=s;u;u&=u-1){
  const i=31-Math.clz32(u&-u),p=(s*n+i)*L;
  for(let v=B^s;v;v&=v-1){
   const j=31-Math.clz32(v&-v),t=(((s|1<<j)*n+j)*L),norm=bits[i]>>j&1,ear=(I>>i&1)&&(O>>j&1);
   if(norm)for(let k=0;k<L;k++)Z[t+k]+=Z[p+k];
   if(ear)for(let k=1;k<L;k++)Z[t+k]+=Z[p+k-1];
  }
 }
 const cc=new Float64Array(L),A=new Float64Array(L);
 for(let i=0;i<n;i++)for(let k=0;k<L;k++){cc[k]+=Z[(B*n+i)*L+k];if(k&&(I>>i&1))cc[k]+=Z[(B*n+i)*L+k-1];}
 for(let k=1;k<L;k++)for(let j=1;j<=k;j++)A[j]+=cc[k]*((k-j)%2?-1:1)*fac(k,j);
 return [...A];
}
function ball(A,r,s){
 let U=0,S=0,w=32;
 for(let j=1;j<A.length;j+=2){
  const a=Math.imul(A[j],pow(j,r)),t=Math.imul(a,pow(j,2**s)-1);
  U=(U+a)|0; S=(S+t)|0;
  if(j>1)w=Math.min(w,v2(t));
 }
 let z=v2(S);
 if(z<=w+s&&z<32)return [U&(2**z-1),z];
 return null;
}
function run(max){
 let M=[0],X=1,C=[],forms=[];
 for(let m=2;m<=max;m++){
  const last=m-1;for(let i=0;i<last;i++)M[i]|=(X>>i&1)<<last;M.push(((1<<last)-1)&~X);X^=(X<<1)|(X<<2);
  for(let cut=1;cut<m;cut++){
   const A=form(M,cut);forms.push([m,cut,A]);
   for(let s=1;s<=5;s++)for(let r=0;r<2**s;r++){let b=ball(A,r,s);if(b&&b[1]<=12)C.push([...b,m,cut,r,s]);}
  }
 }
 return {C,forms};
}

const {forms}=run(11),bank=[[7,3],[8,4],[9,3],[10,4],[10,5],[11,1]];
forms.push([1,0,[0,1]]);
for(let n=2;n<=11;n++){
 const A=forms.find(z=>z[0]===n&&z[1]===1)[2];forms.push([n,0,[0,A.reduce((s,c,j)=>s+c*j,0)]]);
}
let mask=0;
for(const [n,v] of bank){
 const A=forms.find(z=>z[0]===n&&z[1]===v)[2];
 for(let r=0;r<=1;r++){const B=ball(A,r,1);if(!B)throw Error("need verified ball");
  for(let i=B[0];i<32;i+=2**B[1])mask|=1<<(i>>1);
 }
}
if(mask!==65535)throw Error("bank");
let D=new Map([[0,0]]),below=0;
for(const [n,v,A] of forms){
 let set=0;for(let k=0;k<8;k++){
  let u=0;for(let a=1;a<A.length;a+=2)u=(u+Math.imul(A[a],pow(a,k)))&31;
  if(!(u&1))throw Error("odd");
  set|=1<<(u>>1);
 }
 if(n<=10)below|=set;
 for(const [a,b] of [...D]){const c=a|set;if(!D.has(c)||D.get(c)>b+1)D.set(c,b+1);}
}
if(below!==(65535^(1<<11))||D.get(65535)!==6)throw Error("optimality");
function literal(M,v,k){
 const old=Array.from({length:M.length},(_,i)=>i).filter(i=>i!==0&&i!==v),n=old.length,N=n+k;
 const a=(i,j)=>i<n?(j<n?(M[old[i]]>>old[j]&1):(M[old[i]]>>v&1)):
    j<n?(M[v]>>old[j]&1):i<j;
 const B=(1<<N)-1,T=new Float64Array((B+1)*N);
 for(let j=0;j<N;j++)T[(1<<j)*N+j]=1;
 for(let s=1;s<B;s++)for(let i=0;i<N;i++)if(s>>i&1&&T[s*N+i])
  for(let j=0;j<N;j++)if(!(s>>j&1)&&a(i,j))T[(s|1<<j)*N+j]+=T[s*N+i];
 return T.slice(B*N).reduce((x,y)=>x+y,0);
}
let X=1,M=[0],audited=0;
for(let n=2;n<=11;n++){
 const j=n-1;for(let i=0;i<j;i++)M[i]|=(X>>i&1)<<j;
 M.push(((1<<j)-1)&~X);X^=(X<<1)|(X<<2);
 for(const [m,v] of bank)if(m===n){
  const A=forms.find(z=>z[0]===m&&z[1]===v)[2];
  for(let k=1;k<=4;k++){
   if(literal(M,v,k)!==A.reduce((s,b,j)=>s+b*j**k,0))throw Error("literal");audited++;
  }
 }
}
console.log({families:forms.length,audited,minimum:D.get(65535)});

```
