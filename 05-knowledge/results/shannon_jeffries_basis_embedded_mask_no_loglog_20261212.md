# One mask bank does both jobs in universal dice

Following [Kaczynski's all-arity one-power saving](https://github.com/eliottcassidy2000/math/commit/d881e6ea4706461721b33aa5ffdedb57f82b851e), all weak winner rankings on subsets of sizes \(2,\ldots,r\) can be realized simultaneously with distinct integer labels and
\[
F=O_r\!\left(n^{r-1}(\log(n+2))^{\lfloor(r-1)/2\rfloor}\right)
\]
faces per die for every fixed arity cap \(r\). The previous construction also paid a power of \(\log\log n\) to balance the index of its seed bank. Here the seed's own physical index bits are columns of the same bank, so that extra factor disappears. In particular \(r=4\) uses \(O(n^3\log n)\), and \(r=5\) uses \(O(n^4\log^2 n)\). This is a construction bound, not an optimal face count.

## 1. Include the seed coordinate bits in the independence budget

Let \(q=2^m\ge n+1\) be least, \(B=q^{r-1}\), and \(k_0=r-1\). We need \(rm\) mask bits: \(m\) for field labels and \((r-1)m\) for the polynomial address. Use the odd-power columns of the cited proof, with one appended parity coordinate when \(k_0\) is odd. For completeness take the columns
\[
(x,x^3,\ldots,x^{2s-1})\quad (x\in\mathbb F_Q^\times,\ s=\lfloor k_0/2\rfloor)
\]
over a binary field of cardinality \(Q=O_r(m+1)\), adding the constant 1 coordinate in the odd-strength case. Any at most \(k_0\) indexed columns are independent over \(\mathbb F_2\): the odd case excludes odd sums; Frobenius recovers the intervening even power sums, and the power sums through the size of a nonempty zero relation contradict Vandermonde invertibility for distinct nonzero elements.

Let \(d\) be the binary rank of the column family. Reserve \(d\) of the columns forming a basis, and choose the \(rm\) mask columns from the rest. Taking \(Q\) a sufficiently large constant multiple of \(m+1\) ensures this is possible since \(d\le s\log_2 Q+1\). Enumerate the dual vector by the \(d\) evaluations on those basis columns. Thus the physical index \(e_{\rm bin}\), in binary, consists of the basis evaluations themselves. The combined list of physical index bits and the output mask bits is exactly \(k_0\)-wise independent, with only \(2^d=O_r(m^s)\) phases. No conditional independence of the **whole** mask after fixing an index bit is needed or claimed. At \(r=2\), strength one simply uses a single fair bit for all outputs and the index.

Independently enumerate the \(r!\) slot permutations with the fixed-size Prouhet bank of degree \(r-2\) as in the previous proof, using integer index \(e_{\rm slot}\) and \(e=e_{\rm bin}+2^d e_{\rm slot}\). For each physical seed, the permutation templates have equal conditional moments in \(e_{\rm slot}\) through degree \(r-2\).

## 2. Weighted balance using only the bits a summand reads

Use the same degree-\(r\) monic polynomials as Kaczynski, with one reserved point of value zero and \(r-1\) free nonconstant coefficients indexed by \(c\). At a seed denote the value mask by \(A\) and the address mask by \(C\). Put that order at local position \(x=(c\operatorname{xor}C)+Be\). Its actual layer is \(h=h_0+jx\) on the chosen progression. Every seed still fills all \(B\) addresses once.

For a chosen \(t\)-subset, \(2\le t\le r\), the largest-player indicator depends on at most \(t-1\) bits of \(A\) (the branching bit positions of its binary trie), and on the slot permutation for ties. Fix \(c\). In a term \(h^k\) with \(k\le r-t\), average over the Prouhet positions of a fixed slot permutation first. The remaining weight is a polynomial of total degree at most \(k\) in the numerical masked address and \(e_{\rm bin}\). Each bit monomial therefore reads at most \(k\) bits jointly in \(C\) and the physical index. The **total** with the comparison bits is at most \(k+t-1\le r-1\). The basis-embedded bank reproduces exactly the expectation with fully independent bits of all three types.

In that independent comparison model, the averaged address/index weight is independent of \(c\) and of the comparison. Averaging \(c\) gives uniformly random relative polynomial values by interpolation modulo constants. The independent uniform XOR gives uniform absolute values as well; uniform tie-breaking then gives each player a \(1/t\) share. Thus the exact \(h^k\)-weighted balance follows. Expanding the exact layer winner-count product gives the balanced baseline.

At \(e_{\rm bin}=0\) all mask bits are zero. Every slot permutation is still available there. The existing progression layout, disjoint top-fiber addresses, and signed adjacent-switch packets therefore apply **without change**. The number of layer banks depends only on \(r\). This proves the announced upper bound.

The order \(m^{\lfloor(r-1)/2\rfloor}\) of the mask family is optimal **for full strength-\((r-1)\) independence of \(rm\) output mask bits**: the products of signed columns over distinct subsets of size at most \(s\) are pairwise orthogonal, including the constant, since a nontrivial symmetric difference reads at most \(2s\) bits. Thus the phase count must be at least \(\sum_{j\le s}\binom{rm}{j}\). This does not rule out constructions that only make the specific comparison-weight functions fair.

## Replay

The odd-power columns, including the physical basis coordinates, pass 162,857 joint independence subset checks at \(r=4,5,6\). The \(r=4,5\) examples also validate all weighted prefix winners modulo 65521 over 4,227,072 layer/seed choices, with ties averaged exactly.

~~~js

const pop=(v)=>{let x=0;for(;v;v&=v-1)x++;return x};
function mul(a,b,q,poly){let p=0;for(;b;b>>=1){if(b&1)p^=a;a<<=1;if(a&q)a^=poly;}return p;}
function power(x,k,q,poly){let y=1;for(;k;k--)y=mul(y,x,q,poly);return y}
function bank(r,m) {
 const k=r-1,s=k>>1,Q=32,M=5,f=37;
 const cols=Array.from({length:Q-1},(_,j)=>{
  let v=0;for(let i=0;i<s;i++)v|=power(j+1,2*i+1,Q,f)<<(i*M);
  return v|((k&1)<<(s*M));
 });
 const basis=[],rest=[],span=new Map([[0,0]]);
 for(const c of cols){
  if(span.has(c)){rest.push(c);continue}
  const bit=1<<basis.length;
  for(const [x,u] of [...span])span.set(x^c,u|bit);
  basis.push(c);
 }
 if(rest.length<r*m)throw Error("column budget");
 const out=rest.slice(0,r*m).map(c=>span.get(c));
 let checks=0;
 const all=[...basis.map((_,i)=>1<<i),...out];
 function test(i,d,v){if(d){if(!v)throw Error("not jointly independent");checks++;}
   if(d===k)return;
   for(let j=i;j<all.length;j++)test(j+1,d+1,v^all[j]);}
 test(0,0,0);
 const tabs=Array.from({length:1<<basis.length},(_,e)=>{
   let q=0;for(let i=0;i<out.length;i++)q|=(pop(e&out[i])&1)<<i;return q;
 });
 return {tabs,checks,rank:basis.length};
}
const res=[];
for(const r of [4,5,6]){
 const m=3,q=8,f=11,B=q**(r-1),D=65521,A=bank(r,m);
 let checks=0,visited=0;
 if(r<=5){
 const sums=Array.from({length:r-1},(_,i)=>Array.from({length:r-i-1},()=>Array(i+2).fill(0)));
 for(let c=0;c<B;c++){
  const v=Array.from({length:r},(_,x)=>{
    let out=power(x,r,q,f);for(let j=0;j<r-1;j++)out^=mul((c>>(m*j))&(q-1),power(x,j+1,q,f),q,f);return out;
  });
  for(let e=0;e<A.tabs.length;e++){
    const z=A.tabs[e],a=z&(q-1),C=z>>m,h=(17+11*((c^C)+B*e))%D;
    let hi=-1,nhi=0;visited++;
    for(let i=0;i<r;i++){
      const w=v[i]^a;if(w>hi){hi=w;nhi=1;}else if(w===hi)nhi++;
      if(!i)continue;
      let hp=1;
      for(let k=0;k<r-i;k++){
        const weight=(60/nhi)*hp;
        for(let j=0;j<=i;j++)if((v[j]^a)===hi)sums[i-1][k][j]=(sums[i-1][k][j]+weight)%D;
        hp=(hp*h)%D;
      }
    }
  }
 }
 for(const row of sums)for(const s of row)for(const x of s){if(x!==s[0])throw Error("weighted baseline");checks++;}
 }
 res.push({r,jointChecks:A.checks,rank:A.rank,weights:checks,visited});
}
console.log(res);

~~~
