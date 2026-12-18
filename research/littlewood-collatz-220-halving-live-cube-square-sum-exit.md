# A square-sum exit from the 220-halving live four-start cube

Combine [the live lower-ancestor cube](https://github.com/eliottcassidy2000/math/blob/4309ead3abc37a9d135b31052799cc3e96dc7bae/research/cauchy-collatz-swap-cubes-lower-ancestor-ternary-budget.md) with [the square-sum exit from the cheaper four-start cube](https://github.com/eliottcassidy2000/math/blob/2398e5667d38eb7610a89113423e2b7c8242c5e3/research/collatz-485-square-sum-edge-return-91.md). In this more constrained bank the first square-sum exit with four halvings is

    8,103,077 → 1,519,327,       8,103,077+1,519,327 = 3,102².

There is no square-sum exit with one, two or three halvings for this specific marked bank. The four-halving exits have square roots exactly in the positive residue classes **3102, 3216, 6018, 6132 mod 9234**.

For the forward words obtained by swapping (1,55) and (1,163), write x=(2^220 y−C)/81 for the start reaching y. Requiring x≡−1 mod 3 and (2x−1)/3≠0 mod 3 for all four starts gives the single odd class y≡971 mod 1458; the short integer check below verifies this. Positive y in the class is large enough that all four paths are positive and the last ancestor is strictly smaller and live. The formula for the odd step from y to z, with a halvings and y+z=t², is

    y=(2^a t²−1)/(2^a+3),  z=(3t²+1)/(2^a+3),  t even.

At a=1, t²≡3 mod 5 is impossible. At a=2 the terminal requirement gives t²≡3 mod 9, impossible. At a=3, t²≡7 mod 11 is impossible. At a=4, integrality gives t≡±5 mod 19. The terminal requirement mod 729 gives t²≡333=9·37; hence t≡±57 mod 243, since the two roots of 37 mod 81 are ±19. Parity and the two odd-modulus conditions give the four classes above. All are actual exits because the computed odd z forces the designated valuation.

The separate [220/284 aliquot cross-index](https://github.com/eliottcassidy2000/numerology/blob/7df96277424e4b1ea342f7fb2bae498ea95818a5/220/collatz-live-swap-cube-and-amicable-rail-64-gap.md) links 220 with the 64-halving baseline cube; the square-sum exit here is an actual edge of the accelerated map, not an aliquot edge.

```js
const words=[[1,55,1,163],[55,1,1,163],[1,55,163,1],[55,1,163,1]];
const H=220n;
const C=words.map(w=>{let c=0n,h=0n;for(const a of w){c=3n*c+(1n<<h);h+=BigInt(a);}return c;});
const mod=(x,m)=>(x%m+m)%m;
const eligible=y=>C.every(c=>{
  const n=(y<<H)-c;
  if(mod(n+81n,243n))return false;
  return mod((2n*(n/81n)-1n)/3n,3n)!==0n;
});
const ys=[];for(let y=1n;y<1458n;y+=2n)if(eligible(y))ys.push(Number(y));
if(String(ys)!=="971")throw Error("terminal class");
const root=[];for(let t=0;t<9234;t+=2)
  if([57,186].includes(t%243)&&[5,14].includes(t%19))root.push(t);
if(String(root)!=="3102,3216,6018,6132")throw Error("square class");
const y=8103077n,z=1519327n;
for(let i=0;i<4;i++){
 let x=((y<<H)-C[i])/81n;
 let parent=(2n*x-1n)/3n;
 if(parent<=0n||parent>=x||!(parent&1n)||parent%3n===0n)throw Error("parent");
 for(const a of words[i]){
  const raw=3n*x+1n;x=raw>>BigInt(a);
  if(!(x&1n)||(x<<BigInt(a))!==raw)throw Error("valuation");
 }
 if(x!==y)throw Error("terminal");
}
if(3n*y+1n!==16n*z||y+z!==3102n**2n)throw Error("exit");
```
