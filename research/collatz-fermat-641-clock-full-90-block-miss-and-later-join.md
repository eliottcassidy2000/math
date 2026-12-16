# Fermat factor 641 shares the five-packet clock, with a full legal 90-block return

The [41-clock lateral receipt](https://github.com/eliottcassidy2000/math/blob/fc186761c9bdc7f67f63381d3aa234d507f719af/research/collatz-aliquot-pairs-lateral-port-and-aliquot-41-clock.md) has a real smaller-source join at step 22, but the example does not traverse the full 90-block zero-address clock. The [11–19–41 ledger](https://github.com/eliottcassidy2000/math/blob/d3ea08a298de0b6bc09649ac3b70f79c8aca3884/research/collatz-twenty-receipt-aliquot-11-19-41-phase-ledger.md) keeps the other aliquot mark. Here the same four-prime clock completes a full period on both arms of a genuine later join, while the larger arm never drops.

## Same packet clock, different binary clocks

The [archived golden pair census](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/04-computation/experiments/golden_20261007_readers/golden/pair_regularity.out) already contains
```
9^5−8^5 = 3^10−2^15 = 26281 = 41·641.
```
Both factors are prime; both give exact order five for 9/8 (the order divides five and the multiplier is not one). Their powers lift at different rates: the orders modulo 41^b and 641^c are respectively 5·41^(b−1) and 5·641^(c−1), by lifting the valuation of the displayed difference. But doubling has order 20 mod 41 and 64 mod 641. The latter follows from the exact [Fermat F₅ factor](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/results/fermat_pepin_jacobi_conditioned_squaring_law_weil_20261210.md): 2^32≡−1 (mod 641). Thus the binary orders do not transfer to the actual fast-pair clock. At ten blocks the archived square-shell read also applies: 9^10 and 8^10 are the squares of 59049 and 32768; their reflection translation sees both primes, and the signed table formula adds the independent 19 boundary mark.

For the plus table M=4n+1, the centered value X=M+19 advances by 9/8 per fast packet. Mark M=0 mod W, with
```
W=19^a ·11^b ·41^c ·641^d,   a≥2, b,c,d≥1.
K=90·19^(a−2)·11^(b−1)·41^(c−1)·641^(d−1).
```
Then the first return of the table residue under this packet is exactly K. At 11 the order is 10 and the valuation of 9^10−8^10 is one. At 19 the order is 18 and 9^18−8^18≡152 mod 361. Because X≡19 mod W, exactly one digit is lost locally at 19 and none at the other primes. The four lifted local orders give the stated lcm.

## Force the whole clock to run, then attach the actual join

Use the verified [half-offset splice](https://github.com/eliottcassidy2000/math/blob/69f50b889dbedd3f238c64a27da93278040faa87/research/collatz-long-first-meetings-after-fast-pair-ascent.md). For any L≥K pick u≥8192 satisfying these three independent congruences:
```
9^L u ≡396 (mod 512)            (splice legality)
8^L u ≡5   (mod 3)              (reverse compiler misses)
4·8^L u≡19 (mod W)              (primary zero-table phase).
```
The seeds n=8^L u−5 and m=8^L u/2−5 then execute L actual copies of 110. The centered table values of the two arms are 4·8^L u and half of that, so both have exactly the same return period K *to their own residues*, though those residues need not be equal. The large seed satisfies n≡−5 mod 2^20 and 3|n, so all three 20-step tests miss, by the exact [lateral bank](https://github.com/eliottcassidy2000/math/blob/7e9e85f46b8f4c0056aa4efadc6f99c023496654/research/collatz-lateral-first-hit-joins-dyadic-ternary-compiler.md) and the [−5 miss replay](https://github.com/eliottcassidy2000/math/blob/fc186761c9bdc7f67f63381d3aa234d507f719af/research/collatz-aliquot-pairs-lateral-port-and-aliquot-41-clock.md). The two tails 111010000 and 10101001 supply their first actual common vertex at steps 3L+9 and 3L+8; the main seed stays above its initial value throughout after the initial step by the splice inequality for L≥16. There is even a one-step reverse receipt into m: (n−6)/3 is a strictly smaller odd source with T((n−6)/3)=m. This does not turn the height of the meeting vertex into a drop for n.

At the first precisions (a,b,c,d)=(2,1,1,1), take L=90, W=104361851 and u=69019632332 modulo 160299803136, choosing the displayed representative or any larger one. Both complete the full clock, and the first genuine meeting is at **279 versus 278 shortcuts**. The construction continues to any stated precision: repeating the marker can survive arbitrarily much real ascent, while a different, integer receipt certifies the meeting. This is a subfamily with receipts, not a proof of coverage or Collatz convergence.

## Replay at the first precisions

```js
const mod=(x,m)=>(x%m+m)%m;
const inv=(a,m)=>{let [b,x,y]=[m,1n,0n];while(b){const q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error('inv');return mod(x,m);};
function pow(a,e,m){let z=1n;a=mod(a,m);while(e){if(e&1n)z=z*a%m;a=a*a%m;e>>=1n;}return z;}
const ck=x=>{if(!x)throw Error('check');};
const L=90n,W=(19n**2n)*11n*41n*641n, h=8n**L;
const crt=(a,m,b,n)=>a+m*mod((b-a)*inv(m,n),n);
const u0=mod(396n*inv(pow(9n,L,512n),512n),512n);
const u1=crt(u0,512n,mod(5n*inv(h%3n,3n),3n),3n);
const u=crt(u1,1536n,mod(19n*inv(mod(4n*h,W),W),W),W);
const m0=h*u/2n-5n,n=h*u-5n,H=1536n*W;
const play=(x,w)=>{let R=[x];for(const b of w){ck(x%2n===BigInt(b));x=x%2n?(3n*x+1n)/2n:x/2n;R.push(x);}return R;};
const w="110".repeat(Number(L)), F=play(n,w+"111010000"),G=play(m0,w+"10101001");
ck(u>=8192n&&mod(n,3n)===0n&&mod(n+5n,2n**20n)===0n&&mod(4n*n+1n,W)===0n);
const a=pow(9n*inv(8n,W),1n,W);
for(const x of [n,m0]){
 const M=4n*x+1n,X=M+19n;
 for(let j=1n;j<=L;j++)ck((mod(X*(pow(a,j,W)-1n),W)===0n)===(j===L));
}
const extra=(2n*m0-1n)/3n;ck(extra>0n&&extra<m0&&(extra&1n)===1n&&(3n*extra+1n)/2n===m0);
const S=new Set(G.slice(0,-1));
ck(F.at(-1)===G.at(-1)&&F.every((x,j)=>j===0||x>n)&&!F.some(x=>S.has(x))&&!F.slice(0,-1).includes(G.at(-1)));
ck(9n**5n-8n**5n===41n*641n&&pow(2n,32n,641n)===640n&&pow(2n,10n,41n)===40n&&pow(2n,20n,41n)===1n&&pow(2n,4n,41n)!==1n);
ck(mod(9n**10n-8n**10n,121n)!==0n&&mod(9n**10n-8n**10n,11n)===0n);
console.log({u:String(u),H:String(H),W:String(W),n:String(n),small:String(m0),meet:String(F.at(-1)),extra:String(extra),lengths:[F.length-1,G.length-1]});
```
