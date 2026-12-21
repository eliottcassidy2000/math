# The exact long gap is the primorial through depth 131071

Strengthen [Hardy's dyadic logarithmic price](hardy-gilbreath-dyadic-sharp-primorial-price.md) in the same wheel model: the gaps are A,(A+B)/2,B, all even, with 0<A<B, 3|B and 3 not dividing A. Hot means normalized apex 2 at depth t, and all finite prime wheels must be admissible. For every 2≤t≤131071,
```
H = largest power of two <= t
B_min(t) = product of primes <= H+1.
```
This is exact finite-range mathematics, not a claim for all H, and not a realization on consecutive primes.

## A one-dimensional tail test

Hardy's lower bound forces the displayed primorial P to divide B. For the upper bound set B=P (so B is 2 mod 4). It suffices to work at the right endpoint t=2H−1 of each block and place the one short gap at index H, counting from zero. The word is B^H,A,B^(H−1). For smaller t on the same block, take its prefix of length t+1; it remains admissible and H is still a binary submask of t, hence its normalized apex stays 2. Choose A≡B mod 4 and A not divisible by 3 to obtain the required parity and mod-3 rail.

Fix one band prime H+1<p≤2H+1. After dividing offsets by B mod p, the first run is the interval [0,H] and the second is a cyclic interval of length H starting at s=H+A/B mod p. Therefore the entire wheel fills iff the second run contains its missing interval [H+1,p−1]. Writing c=p−H−1 for the number of missing phases, this means
```
 c <= H and (H+1−s mod p) <= H−c .
```
There are exactly 2p−2H−2 allowable phases. For p dividing P the two runs give at most two distinct offsets, assuming odd p, and p=2 sees only one. For primes greater than 2H+1 there are fewer marked offsets than classes.

Instead of aligning *every* band prime, align only an initial part: choose their product Q with 8Q<P when possible, and choose A≡−HB mod Q plus A≡B mod 4. The leftover primes are the largest in the band, so each rejects only a small interval of shifts. Sweep A along this single progression of spacing 4Q, enforcing also 3 not dividing A. In the exact scan all sixteen blocks found a witness within the first three progression positions. At H=2,4,8,16 the chosen A values are 2,10,14,69290. This saves the multiplicative slack from forcing every wheel to align when mere admissibility suffices.

A sufficient general criterion for this construction follows directly. Fix also one nonzero A residue mod 3 and vary the progression index over L consecutive candidates with 0<A<P, now at spacing 12Q. For each leftover p, put f_p=2H+2−p; precisely f_p indices per complete p-period are forbidden. If
```
 sum_p (floor(L/p)+1) f_p < L,
```
some index survives, regardless of the CRT origins. This separates an unconditional finite verification from a sufficient inequality for future blocks; it is not assumed to hold at every scale.

## Replay
```js
const answer=(function(){
function sieve(n){let a=new Uint8Array(n+1),p=[];for(let q=2;q<=n;q++)if(!a[q]){p.push(q);if(q*q<=n)for(let j=q*q;j<=n;j+=q)a[j]=1;}return p;}
function inv(a,p){let u=1,v=0,b=p;while(b){let q=Math.floor(a/b);[a,b]=[b,a%b];[u,v]=[v,u-q*v];}if(a!==1)throw Error("inv");return (u%p+p)%p;}
const ps=sieve(131073),res=[];
for(let H=2;H<=65536;H*=2){
 const B=ps.filter(p=>p<=H+1).reduce((x,y)=>x*BigInt(y),1n), t=2*H-1;
 const band=ps.filter(p=>H+1<p&&p<=t+2);
 let Q=band.reduce((x,y)=>x*BigInt(y),1n),fixed=band.length;
 while(fixed&&8n*Q>=B)Q/=BigInt(band[--fixed]);
 const mod=4n*Q,x=(-BigInt(H)*B%Q+Q)%Q;
 let A=x;while(A%4n!==B%4n)A+=Q;
 const codes=band.slice(fixed).map(p=>{let P=BigInt(p),I=inv(Number(B%P),p);return [p,Number((A+BigInt(H)*B)%P)*I%p,Number(mod%P)*I%p];});
 let a=A,yes=false,j=0;for(;j<100000&&a<B;j++,a+=mod){
  if(a>0n&&a%3n!==0n&&codes.every(([p,u,v])=>{
    const s=(u+j*v)%p, complement=p-H-1,len=H;
    return len<complement||(H+1-s+p)%p>len-complement;
  })){yes=true;break;}
 }
 res.push([H,fixed,band.length-fixed,j,yes,yes?a.toString().length:0,yes&&H<=128?a.toString():null]);
}
return res;})();
if(answer.length!==16||answer.some(x=>!x[4]||x[3]>2))throw Error("primorial witnesses");
console.log(answer);
```

The [39-gap trade components](gauss-gilbreath-39-gap-palette-exact-local-trade-components.md) distinguish local edits from a whole admissibility seam. The [twisted-clock puncture split](gauss-twisted-clock-binary-digit-puncture-budget.md) likewise spends information on a first block and keeps the remaining constraints explicitly, rather than imposing more than needed. The [Frobenius coset block chain](gauss-frobenius-tower-coset-action-block-chain.md) is a separate setting where one shared mark controls all levels of a nested object.
