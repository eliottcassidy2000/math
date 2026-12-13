# Exact minimum for Selfridge's seven-divisor bank

The aim is not to scan k. Starting with the [coupled prime-address register](https://github.com/eliottcassidy2000/abstract-structures/commit/32aa28a4cf1259acca93d9e97abb36f5838c8123), keep the coverage clock and the multiplier congruences separate. For a fixed prime p, the positions n with p|k·2^n+1 are either empty or exactly one class r mod ord_p(2). Its multiplier mark is k≡−2^(−r) mod p. Therefore for Selfridge's seven-prime bank, cover the clock first, then lift each admissible address by CRT. The [original covering is recorded by Jones](https://www.maths.tcd.ie/EMIS/journals/JIS/VOL10/Jones/jones67.pdf#page=4).

The orders for (3,5,7,13,19,37,73) are (2,4,3,12,18,36,9). Their lcm is 36, so the exponent register is exactly the mixed binary–ternary rectangle Z/4 × Z/9. It has precisely 144 full cover addresses when one class is selected per prime. The sorted least positive odd representatives begin

    78557, 2191531, 2510177, 2576089, 7134623.

The address at 78557 is (0,1,1,11,15,27,3). Here 27 is the one depth-two ternary patch of the 37 clock, since ord_37(2)=36 and that prime catches n≡27 mod36. Excluding the prime 37 from that *particular* address uncovers exactly n≡27 mod36 (verify by the residue list). The patch is not a new independent phase of 78557.

Every address corresponds injectively to a multiplier class modulo P=70050435. Listing least odd representatives from the CRT therefore lists all possible multipliers in those classes modulo 2P; the next within the least class is larger than the second displayed representative. A multiplier with some empty slots is covered by this test too: if its nonempty slots cover, extending it by arbitrary slot addresses still covers, and the direct clock test below shows every full cover uses all seven slots. Thus the result shows actual minimality for this *entire seven-prime bank*, not for an arbitrary bank or for the Sierpiński problem.

```js
const P=[3,5,7,13,19,37,73],M=[2,4,3,12,18,36,9],Q=P.reduce((a,b)=>a*b,1);
const inv=(a,p)=>{for(let b=1;b<p;b++)if(a*b%p===1)return b;throw Error('inverse')};
const all=(1n<<36n)-1n;
const R=P.map((p,i)=>{let x=1;const rows=[];
 do {let r=rows.length,m=0n;for(let n=r;n<36;n+=M[i])m|=1n<<BigInt(n);
 rows.push([m,((p-inv(x,p))*(Q/p)*inv(Q/p%p,p))%Q]);x=x*2%p;
 }while(x!==1);
 if(rows.length!==M[i])throw Error('order');
 return rows;
});
let K=[],a=[];
function visit(i,m,k){
 if(i===R.length){
  if(m!==all)return;
  for(let j=0;j<a.length;j++)if(a.reduce((s,b,l)=>l===j?s:s|b,0n)===all)throw Error('redundant');
  const u=k%Q;K.push(u%2?u:u+Q);return;
 }
 for(const [z,c] of R[i]){a.push(z);visit(i+1,m|z,k+c);a.pop();}
}
visit(0,0n,0);K.sort((a,b)=>a-b);
if(K.length!==144||K.slice(0,5).join()!=='78557,2191531,2510177,2576089,7134623')throw Error('census');
```

The 144 covers fall into just two dihedral clock orbits, each of size 72. Apply n↦±n+s mod 36 simultaneously to every marked class. The first representative is Selfridge's address; the smallest odd multiplier representative outside its orbit is 8184977, with address (0,1,1,3,11,23,8). Verification consists of generating the 72 named transforms of both addresses and checking that their union has 144 elements; transport preserves coverage, so the clock census gives exhaustiveness. Thus the 27-phase is not sacred in absolute terms: the phase can be moved by an exponent translation while the integer CRT price changes.
