# The Frobenius strip for hidden tournament determinant units

An all-power trace match modulo a prime power has a particularly rigid form near its first possible size. At precision eight, a hidden-unit pair on ten vertices exists **if and only if** a ten-vertex tournament hides a unit against the transitive tournament. Arbitrary pairs therefore need not be compared at width ten. The weighted-inflation census below does not settle the unrestricted width.

## Rational Frobenius reduction

Write (D_A(z)=det(I-zA)) and (Q=D_B/D_A=Σ_{j ≥ 0} q_jz^j). The all-power trace difference is, up to sign, (zQ'/Q). With (q=p^r), matching at precision (q) is equivalent to (j q_j ≡ 0 (mod q)) for all (j ≥ 1). In particular the reduction of (Q) lies in `F_p[[z^q]]`.

In fact the reduced **rational** function lies in `F_p(z^q)`. To see this, write it in the basis (1,z,…,z^{q-1}) over `F_p(z^q)` and expand each rational coefficient as a Laurent series. The exponents in distinct basis components occupy disjoint residue classes modulo (q), so all but the constant component in this basis vanish. Consequently, after removing a gcd and normalizing constant terms, both reduced numerator and denominator are polynomials in (z^q).

For binary residues and (q ≤ n<2q), the only reduced nonconstant normalized coprime pair is (1,1+z^q), up to swapping. Thus **every** hidden unit in this size range has
```
D_A mod 2 = C(z), D_B mod 2 = (1+z^q) C(z),
degree C ≤ n−q.
```
For ordinary tournament adjacency, each determinant has zero linear and quadratic terms (no loops or antiparallel edges). So (C=1) when (n ≤ q+2); at (n=q+3), it can only be (1) or (1+z^3).

## In the first three widths, a transitive comparator suffices

This part works for any prime power q ≥ 3. Suppose (q ≤ n ≤ q+2), and a hidden-unit pair exists. Reduced rational Frobenius and the same degree/low-term argument give
```
D_A mod p = 1+a z^q, D_B mod p = 1+b z^q, a ≠ b.
```
Indeed, the common factor has degree at most two and its linear and quadratic coefficients vanish, since q ≥ 3.

Put (U=D_A'), (V=D_B'). The matching hypothesis says (D_A V-D_B U ≡ 0 (mod p^r)). If (U,V) are divisible by (p^s) for (0 ≤ s<r), divide by (p^s) and reduce. Denoting the resulting derivatives by (u,v) gives
```
v−u + z^q(av−bu) = 0.
```
The first summand has degree at most (n-1 ≤ q+1); the second begins at degree at least (q+2), since both derivatives have no terms of degree zero or one. Both must vanish, so (u=v=0) because (a ≠ b). Induction yields (D_A',D_B' ≡ 0 (mod q)). Both boards thus individually match a transitive board to precision (q), and the one with a nonzero residue coefficient hides a unit.

For width ten at (q=8), the unrestricted census only needs a search for one determinant with `D mod 2 = 1+z^8` and `j*[z^j]D = 0 mod 8` for its nonconstant coefficients. This condition checks all power traces, not merely a finite prefix heuristic. The recent [arbitrary-pair census](https://github.com/eliottcassidy2000/math/commit/4ca26f33060cabfa7079a0c0ec9829d08d10314d) closes through nine.

## Nonuniform small-core inflation check

Replace vertex (i) by a transitive block of positive size (s_i). The determinant lemma reduces the normalized determinant to `det(I − diag(w_i) A)`, (w_i=(1+z)^{s_i}-1). Its subset expansion has summand ((-1)^{|S|}det(A[S])∏_{i∈ S}w_i). Equal block sizes recover the [uniform six-vertex lift](https://github.com/eliottcassidy2000/abstract-structures/blob/6b257eca567e49bd54ab93bfedd242633ca3f788/matrix-tournament/dyadic-hidden-unit-six-vertex-seed-and-strong-lift.md).

I compared arbitrary pairs in the family at widths ten and eleven: all orientations of six quotient vertices, and all sorted positive block-size lists. Relabeling the quotient permits sorting. This includes quotients of fewer than six vertices, since a transitive block may be split until six blocks are present. The parity strip filters the candidates; (2n) traces suffice since the cross-derivative numerator times (z) has degree at most (2n). The following counts separate candidates without and with an odd degree-eight coefficient, and are labelled counts before deduplication by trace signature.

| Width | Candidate counts | Distinct trace signatures | Shared signatures |
|---:|---:|---:|---:|
| 10 | 4008, 2280 | 6, 9 | 0 |
| 11 | 6656, 4952 | 14, 16 | 0 |

This rules out this family on both sides, not arbitrary tournaments on either side. The initial unrestricted interval was **[10,12]**. The [subsequent ten-vertex witness](https://github.com/eliottcassidy2000/math/commit/16c3db482095eba326f190293f038f718cf301b0) settles the exact minimum.

## Replay (Node.js)

```js
function run(k, Ns) {
  let m=k*(k-1)/2, M=2**m, all=M-1;
  const cache=Array.from({length:1<<k},()=>null);
  let edge=Array.from({length:k},()=>Array(k).fill(0)),bit=0;
  for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)edge[i][j]=edge[j][i]=1<<bit++;
  for(let S=1;S<1<<k;S++){
   const v=Array.from({length:k},(_,i)=>i).filter(i=>S>>i&1);
   if(v.length<3)continue;
   const a=cache[S]=new Int16Array(M);
   function perm(t,U,on,off,sign) {
    if(t==v.length){let free=all^(on|off),q=free;while(true){a[q|on]+=sign;if(q===0)break;q=(q-1)&free}return;}
    for(let j=0;j<v.length;j++)if(j!==t&&!(U>>j&1)){
     let i=v[t],h=v[j],b=edge[i][h];if((i<h?off:on)&b)continue;
     let I=0;for(let l=j+1;l<v.length;l++)I+=U>>l&1;
     perm(t+1,U|1<<j,on|(i<h?b:0),off|(i<h?0:b),I%2?-sign:sign);
    }
   }
   perm(0,0,0,0,v.length%2?-1:1);
  }
  const results=[];
  const mul=(a,b)=>{let p=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)p[i+j]+=a[i]*b[j];return p;};
  for(let N of Ns){
    const seen=new Map(), distinct=[new Set(),new Set()], candidates=[0,0], matches=[];
    function visit(s){
     const P=s.map(x=>{let c=[0],b=1;for(let j=1;j<=x;j++){b=b*(x-j+1)/j;c.push(b)}return c;});
     const groups=Array.from({length:N+1},()=>[]), parity=Array.from({length:N+1},()=>[]);
     const C=[[1]];
     for(let S=1;S<1<<k;S++){
      let i=31-Math.clz32(S);const pp=C[S]=mul(C[S^(1<<i)],P[i]);
      if(cache[S])for(let j=3;j<pp.length;j++)if(pp[j]){
        groups[j].push([cache[S],pp[j]]);
        if(pp[j]%2)parity[j].push(cache[S]);
      }
     }
     for(let b=0;b<M;b++){
      const bitset=parity.reduce((x,vs,j)=>x|((vs.reduce((a,c)=>a^c[b],0)&1)<<j),1);
      if(![1,257,9,2313].includes(bitset)||(N===10&&bitset!==1&&bitset!==257))continue;
      const cls=(bitset>>8)&1;candidates[cls]++;
      const d=groups.map((g,j)=>j===0?1:g.reduce((a,[c,w])=>a+w*c[b],0));
      const t=Array(2*N+1).fill(0);
      for(let j=1;j<=2*N;j++){
        let a=j<=N?-j*d[j]:0;
        for(let i=1;i<j&&i<=N;i++)a-=d[i]*t[j-i];
        t[j]=a&7;
      }
      const h=t.join("");distinct[cls].add(h);
      const old=seen.get(h);
      if(old&&old.cls!==cls&&matches.length===0){matches.push({old,new:{s,b,d,cls}});}
      if(!old)seen.set(h,{s,b,d,cls});
     }
    }
    function gen(s,left,start){
     if(s.length===k){if(left===0)visit(s);return;}
     for(let x=start;x*(k-s.length)<=left;x++)gen([...s,x],left-x,x);
    }
    gen([],N,1);
    results.push({N,candidates,signatures:distinct.map(x=>x.size),matches});
  }
  return results;
}
console.log(JSON.stringify(run(6,[10,11])));
```
