# Highest integral obstructions at a shared tetrahedral edge are explicit moments

**PROVED for the specified small fields.** On V=F_q^4, take the six ports x,y,z,w,a=x+y+z,b=x+βy+w. Read all pinned triples and write L for the lattice of their affine-fibre indicator rows in Z^V. Let h be a signed integer histogram (equivalently an integer linear combination of individual cells).

* Over F₅ at slopes 2 or 3, **5h∈L iff all five affine moments of h vanish modulo 5**: total mass and the four first moments x,y,z,w. Thus the five factors of 25 do not just count five obstructions: their highest residues are exactly affine data.
* Over F₄ at either nontrivial slope, **4h∈L iff the total mass of h is divisible by 4**. In particular 8h∈L iff the total mass is even, and every single cell needs the full factor 16.
* For comparison, the aligned ternary edge has 3h∈L iff the total mass is divisible by 3, while the twisted ternary edge always has 3h∈L.

These are statements about the row lattice of a labelled linear histogram bank, not an ordinary A000568 tournament, a claim of arbitrary integral recovery, or a replacement definition of f/g. They distinguish the information retained by the last Smith digits from the independently known rational recovery.

## 1. Five colors: the five highest digits form the affine module

Write G=Z^V/L and e_v for a unit cell. The [five-color Smith computation](https://github.com/eliottcassidy2000/math/commit/92e0bea188cb5a371f1c0ad0655fcd62f7bebba3) gives 5G≅F₅^5 at either complete slope. Write g(v)=5[e_v] in this group. Since translations preserve L, all translates of a tested relation remain valid.

The exact finite certificate below proves the ten relations

    g(e_i+e_j) − g(e_i) − g(e_j) + g(0) = 0       (1≤i≤j≤4),

where the argument e_i is now a coordinate vector in V. It certifies the corresponding integer row membership, not just consistency on nonnegative histograms. Translations then imply that each increment g(v+e_i)−g(v) is invariant under every coordinate generator e_j. Therefore g(v)=g(0)+Σ_i v_i(g(e_i)−g(0)), with coefficients in F₅. The resulting five vectors span 5G because all g(v) do, and its dimension is five. They are consequently a basis. Expanding 5[h]=Σ_v h(v)g(v) proves the iff, with the five ordinary moments as its coordinates. Exchanging x and y, and rescaling the private coordinate w and the second apex, identifies β with β^-1, so the certificate at 2 transports to 3. Affine-moment vanishing is invariant under this coordinate change.

## 2. Four colors: scalar symmetry forces the surviving digit to be constant

The [four-color Smith list](https://github.com/eliottcassidy2000/math/commit/ce9e4e60b414e58719a055d616941a39d4f65ba4) gives 4G≅Z/4 for either nontrivial slope. Let V act by translation on 4G. Multiplication of the entire histogram's coordinates by a fixed α∈F₄^* of order three also preserves the line lattice. It acts trivially on 4G since Aut(Z/4) has order two. Conjugation by this scalar sends translation by v to translation by αv, so translation by (α−1)v acts trivially. Since α−1 is invertible, every translation acts trivially. Thus all 4[e_v] coincide; they generate 4G and hence their common value has order four. This gives the mass criterion. The ternary aligned case is the same argument using 3G≅Z/3 and the fact that a translation has order three whereas Aut(Z/3) has order two. For the twisted ternary case 3G=0 (both facts are in [Hardy's exact ternary list](https://github.com/eliottcassidy2000/math/commit/d9059e09657b95002b00ac3c7e1ac0278ebee5ce)).

## Archive and source

[Session S311's recursive ternary growth](session311_recursive_symmetry_20261113/RANDOM_GROWTH.md) retains the same path-cover polynomial while the stabilizer changes; the exact match of its small marked states, not that polynomial, determines symmetry growth. Here a common rational rank likewise loses the five affine residues or the one mass residue. A typed shared-edge operation can preserve rational visibility while changing the retained integral readout. Reread [Athanasiadis, Theorem 2.2 and its finite-field counting argument](https://www.sciencedirect.com/science/article/pii/S0001870896900596), via [the full-text copy](https://paperzz.com/doc/8239989/characteristic-polynomials-of-subspace): the intersection poset and its finite-field point counts determine the characteristic polynomial in the good-characteristic range, not Smith residues at exceptional fields. No generic-arrangement result is imported into the modular elimination below.

## Exact row-membership replay

Use modulus 625. There is no prime-to-5 torsion: the sum-of-line projectors after inverting 5 splits the read lattice from its complement, using the product of the commuting complementary projectors. The finite profile already gives exponent 25, so testing membership modulo 625 is equivalent to testing integral membership. At each level below, unit pivot operations eliminate that coordinate on both the read matrix and all target rows. A discarded nonunit column remains in later operations; once no unit remains the entire residual block divides by 5. The replay finds all 625 pivots, with valuations 0:558, 1:62, 2:5, and leaves no target residue. It also counts rational rank via the observable frequency spans independently.

```js
function smith(q,b){
 const p=q===4?2:q;
 const add=(a,b)=>q===4?a^b:(a+b)%q;
 function mul(a,b){if(q!==4)return a*b%q;let v=0;while(b){if(b&1)v^=a;b>>=1;a<<=1;if(a&4)a^=7;}return v;}
 const n=q**4, pts=[];
 for(let t=0;t<n;t++){let a=t,z=[];for(let j=0;j<4;j++){z.push(a%q);a=Math.floor(a/q)}pts.push(z);}
 const labels=pts.map(([x,y,z,w])=>[x,y,z,w,add(add(x,y),z),add(add(x,mul(b,y)),w)]);
 const rows=[],seen=new Set();
 for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)for(let c=b+1;c<6;c++){
   let partition=Array.from({length:q**3},()=>[]);
   for(let i=0;i<n;i++){const l=labels[i];partition[l[a]+q*l[b]+q*q*l[c]].push(i);}
   for(const line of partition)if(line.length){
      if(line.length!==q)throw Error('dependent labels');
      const key=line.join(',');
      if(seen.has(key))continue;seen.add(key);
      const r=new Uint16Array(n);for(const j of line)r[j]=1;
      rows.push(r);
   }
 }
 const queries=[];
 const target=(i,j)=>{const r=new Uint16Array(n);const idx=(v)=>v.reduce((s,a,k)=>s+a*q**k,0);
 const v=[0,0,0,0], w=[0,0,0,0];v[i]=1;w[j]=1;
 const a=idx(v),c=idx(w),k=idx(v.map((a,k)=>add(a,w[k])));
 for(const [z,h] of [[0,1],[a,-1],[c,-1],[k,1]])r[z]=(r[z]+625+p*h)%625;return r;};
 if(q===5&&b===2)for(let i=0;i<4;i++)for(let j=i;j<4;j++)queries.push([i,j,target(i,j)]);
 const outcome={};
 const power=q===4?7:4,spec=[];let mod=p**power,first=0,active=Array.from({length:n},(_,i)=>i);
 for(let lev=0;lev<power;lev++){
   const inverse=new Uint16Array(mod);
   for(let k=1;k<mod;k++)if(k%p)for(let j=1;j<mod;j++)if(k*j%mod===1){inverse[k]=j;break;}
   const keep=[];let start=first;
   for(const c of active){
      let i=first;while(i<rows.length&&rows[i][c]%p===0)i++;
      if(i===rows.length){keep.push(c);continue;}
      [rows[i],rows[first]]=[rows[first],rows[i]];
      const pivot=rows[first++],iv=inverse[pivot[c]],nz=[];
      for(const d of active)if(d!==c&&pivot[d]){pivot[d]=pivot[d]*iv%mod;nz.push(d);}
      pivot[c]=1;
      for(const [i,j,r] of queries){const u=r[c];if(!u)continue;
        for(const d of nz)r[d]=(r[d]+(mod-u)*pivot[d])%mod;
        r[c]=0;}
      for(let j=first;j<rows.length;j++){
        const r=rows[j],a=r[c];if(!a)continue;
        for(const d of nz)r[d]=(r[d]+(mod-a)*pivot[d])%mod;
        r[c]=0;
      }
   }
   spec.push(first-start);
   for(const [i,j,r] of queries)if(!Object.hasOwn(outcome,i+','+j)){
      if(keep.some(c=>r[c]%p))outcome[i+','+j]=lev;
      else for(const c of keep)r[c]/=p;
   }
   for(let j=first;j<rows.length;j++)for(const c of keep){
      if(rows[j][c]%p)throw Error('residual unit'); rows[j][c]/=p;
   }
   active=keep;mod/=p;
 }
 // independent rational rank: mark observable frequencies from port spans
 const W=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,1,1,0],[1,b,0,1]],freq=new Set();
 for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)for(let c=b+1;c<6;c++)for(let i=0;i<q;i++)for(let j=0;j<q;j++)for(let k=0;k<q;k++){
    let x=0;for(let d=3;d>=0;d--)x=x*q+add(add(mul(i,W[a][d]),mul(j,W[b][d])),mul(k,W[c][d]));freq.add(x);
 }
 if(spec.reduce((a,b)=>a+b,0)!==freq.size)throw Error('rank mismatch');
 return {q,b,lines:rows.length,spec,free:active.length,outcome};
}

const a=smith(5,2);
if(a.lines!==1750||a.free!==0||String(a.spec)!=="558,62,5,0"||
   Object.keys(a.outcome).length)throw Error('membership certificate');
console.log(a);
```
