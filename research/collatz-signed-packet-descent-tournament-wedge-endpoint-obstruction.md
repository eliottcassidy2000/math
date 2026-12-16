# A two-counter Collatz descent certificate and its finite-wedge obstruction

This uses the archived [one-eighth wedge and cubic coordinate](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md), [signed table seams](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/research/collatz-two-table-rails-exact-overlap-and-delayed-seams.md), and the atlas distinction between [a larger tournament and transport of the same marked root](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md). The [same-address budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) asks which part of the valuation word has to be retained. Here are a sufficient pair of counters for one packet and a matching obstruction to replacing the second counter by any fixed endpoint residue bank. Neither statement proves that every trajectory eventually descends.

## Exact comparison for one odd run and its following even run

Use the shortcuts T_s(n)=(3n+s)/2 on odd n and n/2 on even n, with s=+1 or −1. Start at a positive odd n, excluding the minus shortcut fixed point n=1. Write
```
n+s = 2^a u,    u odd,
b = v2(3^a u−s),    y = (3^a u−s)/2^b.
```
The states before the first even one are 3^j 2^(a−j)u−s, so a is exactly the number of odd shortcuts and b exactly the number of following even shortcuts before the next odd state y. In the old table chart the source and target are still marked by the exact sizes 4n+s and 4y+s. The cubic valuation coordinate from the archive can read the even-run length at the even endpoint; it cannot replace that length by a fixed truncation.

Let D=2^(a+b)−3^a. The displacement is
```
2^b(n−y) = D u − s(2^b−1).
```
There is an exact integer correction: D u≡−s (mod 2^b). For s=+1 and D>0, the smallest possible positive value of D u is 2^b−1, so y≤n; if D<0, y>n strictly. For s=−1 and D<0, apply the same argument to −D u to get y≥n; if D>0, y<n strictly. Equality is checked by one exact multiplication D u=s(2^b−1). Thus comparison of the powers of 2 and 3 alone determines the weak direction, without losing the affine term or comparing different integer lifts. In particular b≥ceil(a log2(3/2)) is the contraction threshold on both rails. This is a statement about one packet only.

There are two different triangle/pentagon checks:

- The actual unhalved trajectory expands each odd shortcut into two steps, so a one-packet cycle has length 2a+b. At length three, (a,b)=(1,1), D=1, and closure forces s=+1,u=1, giving 1→4→2→1. At length five the possibilities are (1,3) and (2,1). The first has D=13 and cannot divide 7; the second has D=−1 and forces s=−1,u=1, giving 5→14→7→20→10→5. This classifies only cycles with one odd run. The minus unhalved 1→2→1 comes from the excluded shortcut fixed point.
- If the mark instead counts three or five **odd shortcuts**, the positive-rail descent tests are u≡3 mod 4 for a=3, and u≡3 mod 8 for a=5. On the minus rail the corresponding residues are 1 mod 4 and 5 mod 8. The thresholds are b=2 and b=3; no ties occur at these two run lengths (the positive D at the thresholds is 5 and 13, already above 3 and 7). These short checks use one or two bits of the odd part u. Do not identify run length, cycle length, degree or girth. The atlas [curvature and duality card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md) makes the analogous distinction between an odd cycle and branching geometry in a Moore or Platonic skeleton.

## Both endpoints can look identical in every fixed bank

Fix any precision L=2^B M with M odd, using B≥1 (this also handles odd-only banks by refinement). Choose a so that b_*=ceil(a log2(3/2))>B. Set b_-=b_*−1 and b_+=b_-+ord_M(2), using order 1 when M=1. Both are at least B and they straddle the threshold. For each b prescribe the same odd part of the return v≡1 mod 2^B by imposing
```
3^a u − 1 ≡ 2^b (mod 2^(b+B)),
u ≡ 1 (mod M).
```
This CRT class has infinitely many positive members. It makes the 2-adic valuation exactly b. All chosen u agree mod 2^B because b≥B, hence the initial n agree mod L. Their return y agrees mod 2^B by construction and mod M since 2^(b_+−b_-)≡1 mod M. One packet ascends, and the other strictly descends after choosing u sufficiently large to avoid the sole possible equality. The two exact table sizes consequently agree mod 4L at the corresponding endpoints. This obstruction concerns residue-only wedge summaries, not access to the full labelled multiplication tables or the marked b. For example at L=8, both a=6 and both endpoints have residues 7→1:
```
7231 → 10297    (b=3, ascent)
15935 → 11345   (b=4, descent)
```

A second restriction on size-only arguments concerns one-step rankings: no fixed finite lexicographic tuple of nonnegative eventually quasipolynomial statistics in the size n can strictly decrease at every shortcut outside the trivial orbit. For a common period L, take n=−1+2Lt, so T_+(n)=−1+3Lt is larger in the same residue class. Every polynomial component in that class eventually is either constant or increasing, since nonnegative values at arbitrarily large positive t force a positive leading term if nonconstant. This applies, for example, to a fixed template of transitive tournament blocks of residue-affine sizes and any finite list of induced motif counts: expand each count over the fixed choices of block memberships using binomial polynomials. It does not restrict arbitrary root-sensitive encodings or rankings of larger packets.

The constructive use is to bind (a,b) to the same marked root using the two exact divisibilities, then certify an entire block with one comparison. Any approach using these certificates still must prove that every nontrivial orbit sees a descending packet or a concatenation crossing below its initial size; more tournament vertices do not prove that coverage.

## Exact replay

```js
const T=(n,s)=>n%2n?(3n*n+s)/2n:n/2n;
const v2=x=>{let j=0;while(!(x&1n)){x>>=1n;j++;}return j;};
const mod=(x,m)=>(x%m+m)%m;
const inv=(a,m)=>{let [b,x,y]=[m,1n,0n];while(b){const q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error('inverse');return mod(x,m);};
function packet(n,s){const a=v2(n+s),u=(n+s)>>BigInt(a),q=3n**BigInt(a)*u-s,b=v2(q),y=q>>BigInt(b);return {a,b,y,u};}
function cutoff(a){let p=3n**BigInt(a),q=1n<<BigInt(a),b=0;while(q<p){q*=2n;b++;}return b;}
let checks=0;
for(const s of [1n,-1n])for(let n=3n;n<=10001n;n+=2n){
 const {a,b,y,u}=packet(n,s);let t=n;
 for(let i=0;i<a;i++){if(!(t&1n))throw Error('odd run');t=T(t,s);}
 for(let i=0;i<b;i++){if(t&1n)throw Error('even run');t=T(t,s);}
 if(t!==y||!(y&1n)||(b>=cutoff(a)?y>n:y<n))throw Error('packet');
 if((a===3||a===5)&&(b>=cutoff(a))!==(mod(u,2n**BigInt(cutoff(a)))===mod(3n*s,2n**BigInt(cutoff(a)))))throw Error('wedge');
 checks++;
}
function examples(B,M){
  let ord=1,z=2n%M;while(z!==1n%M){z=2n*z%M;ord++;}
  let a=1;while(cutoff(a)<=B)a++;
  const g=1n<<BigInt(B),bm=cutoff(a)-1,bp=bm+ord,p=3n**BigInt(a);
  const rows=[bm,bp].map(b=>{
    const D=1n<<BigInt(b+B),u0=mod((1n+(1n<<BigInt(b)))*inv(p,D),D);
    const u=u0+D*mod((1n-u0)*inv(D,M),M)+D*M;
    const n=(u<<BigInt(a))-1n;
    const out=packet(n,1n);
    if(out.a!==a||out.b!==b)throw Error('bad carry');
    return {n,y:out.y,a,b};
  });
  if(rows[0].y<=rows[0].n||rows[1].y>=rows[1].n||
     mod(rows[0].n-rows[1].n,g*M)!==0n||mod(rows[0].y-rows[1].y,g*M)!==0n)throw Error('alias');
  return rows.map(o=>[String(o.n),String(o.y),o.a,o.b]);
}
console.log({checks,mod8:examples(3,1n),mod840:examples(3,105n),mod7936:examples(8,31n)});
```
