# The odd-failure terminal collar cannot even have a short linear recurrence

Use the [constant-collar reverse Lucas veto](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-odd-failure-terminal-parity-not-constant.md), the [terminal collar of a first failure](https://github.com/eliottcassidy2000/abstract-structures/blob/48e23da31407487d90471d63c7fcb572d6c5fba9/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md), and [Lucas rank-one pulses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/terminal-lucas-rank-one-shared-strip.md). We allow non-dyadic periods and more general binary recurrences, with no hypothesis on raw origin height. This is a necessary condition at an *odd first failure*, not a veto for even first failures or a proof of Gilbreath.

## Filter the reversed word and preserve the degrees

Let d be an odd first-failure depth, s its last previous odd wall depth, and r_j=b_(d−j) the reversed top parities through d. The reversed row-s strip is (0,1,…,1): its left-wall entry is 1, earlier zero wall differences force the row-s strip flat from that end, and the rightmost entry is one higher than the final odd height. In forward-shift notation Δ=1+S, this says Δ^s r(j)=0 at j=0 and 1 at every j≥1 where defined.

Suppose a nonzero filter G(S)=Σ_(i=0)^q γ_i S^i of degree q≤s annihilates the entire terminal collar r_0,…,r_s on every valid output address. Put v=G(S)r. Then v is zero through index s−q and

    Δ^s v(j) = G(1) + γ_0 [j=0].

For V(z)=Σ v_j z^j on the available finite range, multiplication by (1+z)^s converts the last identity into

    (1+z)^s V(z) = C(z) + G(1) z^(s+1)/(1+z),

where C is supported in degrees s−q+1,…,s, a total of q addresses. These finite identities are read only through the available output index d−q; all generating series may be truncated there. For j≥1 and s≥1, v_j is therefore a sum of at most q Lucas columns of degree s−1 and, when G(1)=1, one more of degree s. A monomial at exponent s−ℓ of C has values binom(j+ℓ−1,s−1), with the usual zero below the binomial diagonal. The additional term has values binom(j−1,s). In particular for a period q, G(S)=1+S^q and the extra column is absent. The zero convention at negative indices is never needed for the rank witness.

Read v_(d−q−i) from the actual anchored sequence as Σγ_k b_(i+q−k), i=Bu+v on a B-by-B square with B a power of two. If d≥B²+q, the reversed index is ≥1. Each column above has binomial upper argument L−Bu−v for some fixed L. For each of the at most two borrow regions in the low coordinate v, Lucas factors this binomial test into one function of u times one function of v. Its matrix rank over F₂ is at most two. Thus an annihilating filter forces rank at most 2q for a period, or 2(q+1) in general. This is the same split as the retarded pulse test, but the object priced here is a terminal recurrence, not a path's number of turns.

## Actual-prime certificates

The anchored bit at depth 257 is one, by the direct Pascal read checked below. It ensures s≥257 whenever d>257, so all tested q are inside the claimed terminal collar.

- All 2,047 nonzero filters of degree at most 10, using B=64, have rank at least 61 and exceed their proposed bound by at least 39. Thus at every odd first-failure depth d≥4,106 the terminal collar has no binary constant-coefficient recurrence of order ≤10 (equivalently none in reverse orientation).
- For every period 1≤q≤255, using B=512, all ranks exceed 2q by at least two. Thus at every odd first-failure depth d≥262,399 the terminal collar has no such period, **whether dyadic or not**. Earlier standalone witnesses: B=128, q≤63 gives d≥16,447; B=256, q≤127 gives d≥65,663.

These are finite anchored matrix witnesses with permanent validity above their stated onsets. They do not assume that a candidate failure has a short recurrence, and they do not assert that a terminal collar with large recurrence complexity actually allows an orange route.

```js
function audit(B,Q,lim){
 const sp=new Uint8Array((lim>>1)+1),p=[];
 for(let k=3;k*k<=lim;k+=2)if(!sp[k>>1])for(let x=k*k;x<=lim;x+=2*k)sp[x>>1]=1;
 for(let k=3;k<=lim&&p.length<=B*B+Q;k+=2)if(!sp[k>>1])p.push(k);
 if(p.length!==B*B+Q+1)throw Error("prime cutoff");
 const tags=p.slice(1).map((x,i)=>((x-p[i])/2)&1), row=[];
 for(let x=0;x<B;x++){
  let u=0n;for(let k=B+Q-1;k>=0;k--)u=(u<<1n)|BigInt(tags[B*x+k]);row.push(u);
 }
 const mask=(1n<<BigInt(B))-1n, R=[];
 for(let q=1;q<=Q;q++){
  const P=new Map();let r=0;
  for(const u of row){let v=(u^(u>>BigInt(q)))&mask;
   while(v){const k=v&-v;if(!P.has(k)){P.set(k,v);r++;break;}v^=P.get(k);}
  }
  R.push(r);
 }
 return [Math.min(...R),Math.max(...R),Math.min(...R.map((x,i)=>x-2*(i+1))),p.at(-1)];
}
function recAudit(B,Q,lim){
 const c=new Uint8Array(lim+1),p=[];
 for(let q=2;q*q<=lim;q++)if(!c[q])for(let x=q*q;x<=lim;x+=q)c[x]=1;
 for(let q=3;q<=lim&&p.length<=B*B+Q;q+=2)if(!c[q])p.push(q);
 if(p.length!==B*B+Q+1)throw Error("prime cutoff");
 const b=p.slice(1).map((x,i)=>((x-p[i])/2)&1),full=[];
 for(let x=0;x<B;x++){let v=0n;for(let j=B+Q-1;j>=0;j--)v=(v<<1n)|BigInt(b[B*x+j]);full.push(v);}
 const mask=(1n<<BigInt(B))-1n;let lo=B,margin=B,t=0;
 for(let q=0;q<=Q;q++)for(let f=1<<q;f<1<<(q+1);f++){
  const shifts=[];for(let j=0;j<=q;j++)if((f>>j)&1)shifts.push(BigInt(q-j));
  const M=new Map();
  for(const u of full){let v=0n;for(const j of shifts)v^=u>>j;v&=mask;
   while(v){const k=v&-v;if(!M.has(k)){M.set(k,v);break;}v^=M.get(k);}
  }
  lo=Math.min(lo,M.size);margin=Math.min(margin,M.size-2*(q+1));t++;
 }
 const w=d=>{let a=0;for(let j=d;;j=(j-1)&d){a^=b[j];if(!j)return a;}};
 return [lo,margin,t,p.at(-1),w(257)];
}
if(String(recAudit(64,10,50000))!=="61,39,2047,39019,1")throw Error("filters");
if(String(audit(128,63,200000))!=="126,128,1,181459"||
   String(audit(256,127,900000))!=="254,256,1,823243"||
   String(audit(512,255,4000000))!=="509,512,2,3685211")throw Error("periods");
```
