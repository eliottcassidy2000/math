# Joining Pascal blocks costs one more residue on a one-mark wheel

Fix an odd prime p. Normalize a unit filler to 1. Let R≥4 be a dyadic period, repeated k≥2 times in each block; every period has one marked gap in the same position. Two consecutive blocks, with distinct marked gap residues and a **single common walk of cumulative addresses**, can avoid zero modulo p exactly when **R+k≤p**. With independently restarted blocks the [prior criterion](https://github.com/eliottcassidy2000/math/blob/9e7a3e37dc0f47b7c70b66d6ad8f5e146f1dae6e/research/gilbreath-pascal-wheel-one-mark-exact-quadratic-construction.md) allows R+k≤p+1. The difference is the actual shared boundary, not an extra assumption about primality.

## Shared boundary and a matching construction

Write j for the number of filler gaps before the mark in a period. Around any internal period boundary the previous suffix has R−1−j filler gaps and the following prefix j. Thus if its address is x the cumulative addresses include the entire interval [x−(R−1−j), x+j] modulo p. At the seam between the two letters this remains true: those gaps are filler on both sides. If the returns are T and V, they differ, so one is nonzero. A nonzero first return gives k boundary centers T,2T,…,kT including the seam. A nonzero second return gives k centers kT,kT+V,…,kT+(k−1)V. Either way the union contains R+k−1 residues or the whole field, whichever is smaller. To see it, translate one interval by successive nonzero generator steps; any proper nonempty set strictly grows on adding its translate. Avoiding zero consequently requires R+k−1≤p−1.

Conversely put each mark first (j=0), pick the two returns T=1 and V=0, and concatenate the blocks in that order. These correspond to different marked gap residues, and can be lifted to genuinely positive gap sizes (or positive even sizes since p is odd). The cumulative address set before translating the initial start is exactly the interval [2−R,k], reduced mod p: the full border intervals centered at 1,…,k cover it, the initial address 0 lies within, and the final partial run is contained in the interval at k. If R+k≤p the interval omits a residue; translate once to make that residue zero. All period returns and boundary positions are unchanged. The two marked residues can be encoded by two source letters distinct mod p and a common nonzero scale.

More generally for a nonwrapping Pascal mask with period H and border filler length L, if the two blocks each repeat N≥2 times, the same seam adds one translation compared with independent starts. Provided the filler is nonzero and the two letters differ mod p, at least one return is nonzero. A legal joined pair satisfies **N≤p−L−1**, whereas the [independent-start border bound](https://github.com/eliottcassidy2000/math/blob/36dd173639ca9da15c34a9dcf2d2eeaedbcf3791/research/gilbreath-pascal-mask-two-block-prime-wheel-sharper-cutoff.md) gives N≤p−L. The one-mark case attains the joined bound.

This connects the residue-tree border rule to a real adjacency constraint on a prospective prime-gap template. It does not realize these templates on consecutive primes and does not constrain every interior prime triangle or the left edge at 2.

## Exact wheel check

The replay exhausts returns and the mark position at the two threshold values for every odd prime through 101. It checks residues, not primality of any proposed gap endpoints.

```js
function prime(p){for(let i=2;i*i<=p;i++)if(p%i===0)return false;return p>1;}
function possible(p,R,k) {
 const all=(1n<<BigInt(p))-1n;
 for(let j=0;j<R;j++){
  const vals=[];
  for(let T=0;T<p;T++){
   let x=0,mask=1n;
   for(let z=0;z<k*R;z++){
    x=((x+(z%R===j?T-R+1:1))%p+p)%p; mask|=1n<<BigInt(x);
   }
   if(mask!==all)vals.push([T,mask]);
  }
  for(const [T,a] of vals) for(const [V,b] of vals) if(T!==V) {
   const s=BigInt(k*T%p);
   if((a|(((b<<s)|(b>>(BigInt(p)-s)))&all))!==all)return true;
  }
 }
 return false;
}
for(let p=5;p<=101;p+=2)if(prime(p))for(let R=4;R<p;R*=2){
 const k=p-R;
 if(possible(p,R,k+1))throw Error("bad upper cutoff");
 if(k>=2&&!possible(p,R,k))throw Error("bad construction");
}
```


## Joined cutoffs for all 51 primes from 37 through 300

Let W(p) be the largest product of two powers of two R,k≥2 with R+k≤p−1. For p≥37 a maximizing period can be taken at least 4, so the joined one-mark construction above attains W. The [independent-start census](https://github.com/eliottcassidy2000/math/blob/b6345aad5a790cf0a8a76873eeb6fb9c26c331bf/research/ramanujan-gilbreath-two-amplitude-wheel-sharp-quadratic-scale.md) reduces the only larger candidate to 2W. The joined census below tests **every** mask at that candidate for each of the 51 primes in the range: all fail. Thus the exact maximum joined width is W throughout the checked range. In particular requiring a shared seam eliminates the three independent-start doublings at 47, 127 and 191, leaving 256, 2048 and 4096, respectively. This is a finite result; no all-prime classification is claimed.

The search uses the length-(L+1) border translated by k centers including the seam to discard returns whose centers leave no room for a missing residue. In the surviving mask calculation, one-period bitmaps are doubled by rotation to reach k periods. The second block's bitmap is rotated by the **actual endpoint kT**, not by a separately selected phase. This is what tests the physical join.

```js
const md=(x,p)=>(x%p+p)%p;
const W=p=>{let w=0;for(let h=2;h<p;h*=2)for(let k=2;h+k<=p-1;k*=2)w=Math.max(w,h*k);return w;};
function joined(p,b){
 const all=(1n<<BigInt(p))-1n;
 const rot=(a,s)=>{s=BigInt(s);return ((a<<s)|(a>>(BigInt(p)-s)))&all;};
 for(let h=1;h<=p-2;h*=2){
  const P=2*h,k=b/P;if(!Number.isInteger(k)||k<2||h+k>=p)continue;
  const gap=Array.from({length:p},(_,T)=>{const a=[...new Set(Array.from({length:k},(_,i)=>i*T%p))].sort((x,y)=>x-y);let g=a[0]+p-a.at(-1);for(let i=1;i<a.length;i++)g=Math.max(g,a[i]-a[i-1]);return g;});
  for(let L=h;L<=Math.min(P-1,p-k-1);L++){
   const f=P-1-L,m=2**(f.toString(2).replace(/0/g,"").length);
   const gs=Array.from({length:p},(_,G)=>[G,(P-m+m*G)%p]).filter(([G,T])=>gap[T]>L+1);
   if(gs.length<2)continue;
   for(let j=0;j<=L;j++){
    const a=[];
    for(const [G,T] of gs){
     let x=0,V=1n;
     for(let i=0;i<P;i++){const z=i-j;x=(x+(z>=0&&(z&~f)===0?G:1))%p;V|=1n<<BigInt(x);}
     for(let q=1;q<k&&V!==all;q*=2)V|=rot(V,q*T%p);
     if(V!==all)a.push([G,T,V]);
    }
    for(const [G,T,A] of a)for(const [H,U,B] of a)if(G!==H&&(A|rot(B,k*T%p))!==all)return {P,k,f,j,G,H,T,U};
   }
  }
 }
 return null;
}
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1;}
let n=0;for(let p=37;p<=300;p++)if(prime(p)){const w=W(p);if(joined(p,2*w))throw Error("doubled witness "+p);n++;}if(n!==51)throw Error("prime count");
```
