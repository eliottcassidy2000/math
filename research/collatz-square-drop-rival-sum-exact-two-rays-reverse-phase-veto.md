# Exactly two rival-sum square-drop rays, with a reciprocal raw-chord veto

The [square-drop control with square n+z](https://github.com/eliottcassidy2000/math/blob/9a1180f25e2c9471dfccadbbdd0754367d28c989/research/collatz-square-drop-and-rival-sum-live-without-raw-chord.md) gives one infinite family in the four-odd cooling model. Here is the exhaustive classification, and a direct veto for the omitted raw chord starting from **these** Pell rays rather than from the independently classified raw-chord rays.

Write d² for the first drop, y=2d², m=(8d²+1)/81, n=16m−1, and z=(2y−1)/3 for the ordinary one-hop fresh rival. Requiring n+z square is equivalent to w²−59d²=−23 with 9|w, d odd and 8d²+1≡0 mod81. Then n+z=(2w/9)². Indeed n+z=4(59d²−23)/81, with w chosen positive. An integral chord square forces w=9√(n+z)/2 to be an integer by parity. Neither construction requires z itself to be square.

## Exact census

The unit ε=530+69√59 has norm one. For positive w,d, reduce α=w+d√59 to [√23, ε√23). The corresponding w≥0 and d=(α+23/α)/(2√59)<400; here ε<1061, √23<5 and 2√59>14. The only reduced pairs are **(6,1) and (891,116)** (the exact integer range is checked below). On these rays the state modulo 162 has period 54, and the required marks give j≡2 and j≡3 mod6, respectively. Thus both rays are genuine and both have stride ε⁶ after marking. The first starts at d=1,000,639; the second at d=138,156,486,481. The least seed is the earlier witness 1,582,267,114,383. The exact asymptotic number of seeds through H is log(H)/(6 log ε)+O(1): each of two disjoint rays uses exponent stride six and n grows quadratically in d. The above controls are positive fresh joins before the first drop, since substituting d gives z<n<y and d²<n for d≥2.

## The raw chord cannot be added

Write h≥0 for the exponent of ε⁶ on either *already marked* ray. The raw chord n+y=(290d²−65)/81 has the following exact square-residue masks:
```
prime      first ray          second ray
    3      h≡1 mod3           h≡1 mod3
  251      h≡2 mod3           h≡0 mod3

   17      h odd              h even
  239      h even             h odd
```
In each pair of rows the allowed phases are disjoint. Each individual test accepts infinitely many lifts on each ray. This provides two independent checks of incompatibility on one exponent, without using the [mod-61 obstruction on the *other* pair of Pell rays](https://github.com/eliottcassidy2000/math/blob/d3ab650d783e7780764f91e317a18b3f47f42149/research/collatz-square-drop-rays-ordinary-rival-sum-veto-mod61.md). The factor 81 is handled exactly by reading the numerator modulo 81p and dividing after taking an integer representative.

```js
const D=59n,eps=[530n,69n],sep=([w,d],a=eps)=>[a[0]*w+D*a[1]*d,a[1]*w+a[0]*d];
function root(n){let l=0n,h=n+1n;while(h-l>1n){const x=(l+h)/2n;if(x*x<=n)l=x;else h=x;}return l;}
const red=[];
for(let d=1n;d<400n;d++){
 const q=D*d*d-23n,w=root(q);
 if(w*w===q&&530n*w-4071n*d<0n)red.push([w,d]);
}
if(String(red)!=="6,1,891,116"||530n**2n-59n*69n**2n!==1n)throw Error("reduction");
const starts=[];
for(let t=0;t<2;t++){
 const z=red[t],P=162n;let p=z.map(x=>x%P),j=0,hits=[];
 do{const [w,d]=p;if(w%9n===0n&&d%2n===1n&&(8n*d*d+1n)%81n===0n)hits.push(j);
    p=sep(p).map(x=>x%P);j++;
 }while(String(p)!==String(z.map(x=>x%P)));
 if(j!==54||String(hits)!==String(Array.from({length:9},(_,j)=>6*j+2+t)))throw Error("mark");
 let q=z;for(let i=0;i<2+t;i++)q=sep(q);starts.push(q);
}
if(String(starts)!=="7686054,1000639,1061200108674,138156486481")throw Error("phase starts");
let U=[1n,0n];for(let j=0;j<6;j++)U=sep(U);
for(const [p,period,m,phases] of [
 [3,27,3,[1,1]],[251,9,3,[2,0]],[17,36,2,[1,0]],[239,72,2,[0,1]]
]){
 const Q=BigInt(p),M=81n*Q,squares=new Set(Array.from({length:p},(_,i)=>BigInt(i*i%p)));
 for(let t=0;t<2;t++){
   const start=starts[t].map(x=>x%M);let z=start,h=0;
   do{const d=z[1],x=290n*d*d-65n;
       if(x%81n!==0n||squares.has((x/81n)%Q)!==(h%m===phases[t]))throw Error("chord mask");
       z=sep(z,U).map(x=>x%M);h++;
   }while(String(z)!==String(start));
   if(h!==period)throw Error("phase period");
 }
}
```
