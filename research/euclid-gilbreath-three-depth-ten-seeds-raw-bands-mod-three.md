# Replacing the three folded height reads with coarse raw data

[Fermat's parity-set certificate](./fermat-gilbreath-prime-gate-parity-sets-and-three-named-reads.md) left seven residual depth-10 panels. They were discharged by three folded height reads, each of value 1. Here those three answers can be derived without any exact raw half-gap or endpoint span. This replaces the three height reads only; the original panels still require their folded cap and binary-lane hypotheses. No inference is made about the leading prime-2 wall.

For each named cell, keep the band {4k+1,...,4k+4} and parity for every raw half-gap in its cone. Each pair of compatible half-gaps differs by 2 and so induces two different mod-3 transitions on the running prime. Start with the initial prime's class mod 3; at every step reject residue 0. This is necessary for consecutive primes in these intervals, but does not assert that a surviving tape is realized by primes. In particular the endpoint and all intermediate prime magnitudes are withheld; we do not even impose the terminal residue. Run the actual integer difference triangle on every survivor, not an independent local height envelope.

| Fold | Last prime (label only) | Initial prime (only mod 3 used) | surviving coarse tapes | values at cell |
|---:|---:|---:|---:|---:|
| 10 | 8837 | 8741 | 17 | 1 |
| 30 | 1446619 | 1446131 | 3451 | 1 |
| 30 | 1551853 | 1551289 | 1202 | 1 |

These rows are computed using consecutive primes from a sieve up to 1551853 to prepare the bands and parities. The replay below needs only the coarse inputs. In the first cone one can even erase the parities at zero-based sites 1,3,4,5,6,7,9, leaving 4 parities: all 4989 allowed tapes still fold to 1. This is a witness, not an optimality claim. To replay it, replace those positions in the parity string by '?', set B to 4k+1 at '?' positions, and at such positions loop over all four values B[i],...,B[i]+3.

A genuine limitation: the last cone has a hot tape even if its exact endpoint span is given and every raw band and parity is kept, when the wheel is dropped. One such half-gap tape is
```
25,16,8,33,7,2,8,11,3,26,13,6,2,8,1,2,10,6,3,6,5,7,3,10,1,10,1,7,9,1,32
```
It is a compatible numeric tape before sieving, not a block of consecutive primes. Thus endpoint information does not replace the shared running residue.

```js

function check(start,band,parity){
 const B=band.map((k,i)=>4*k+(parity[i]==="1"?1:2));
 const tape=[], hist={};
 function go(i,r){
  if(i===B.length){
   const t=tape.slice();
   for(let j=t.length-1;j>0;--j)for(let k=0;k<j;k++)t[k]=Math.abs(t[k]-t[k+1]);
   hist[t[0]]=(hist[t[0]]||0)+1; return;
  }
  for(const x of [B[i],B[i]+2]){
   const s=(r+2*x)%3;
   if(s===0)continue;
   tape[i]=x;go(i+1,s);
  }
 }
 go(0,start%3);return hist;
}
for(const [start,B,p] of [[8741,[0,0,0,2,0,2,0,1,0,1,0],"11010000111"],[1446131,[4,0,2,0,0,3,0,0,1,0,2,2,1,1,3,0,2,1,1,2,1,1,0,1,4,5,0,3,2,0,0],"0110111101001011010110000100011"],[1551289,[6,3,1,8,1,0,1,2,0,6,3,1,0,1,0,0,2,1,0,1,1,1,0,2,0,2,0,1,2,0,7],"1001100110100010001011101011110"]])console.log(start,check(start,B,p));
```
