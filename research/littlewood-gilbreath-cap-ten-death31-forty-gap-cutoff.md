# Cap ten at the last possible parity death: exactly forty gaps in the wheel

At ordinary prime gap cap ten, count depth starting from the half-gap input row at depth 0. Call the first all-even row the *parity death*. The [31-gap height-three bound](https://github.com/eliottcassidy2000/math/blob/17a897d4d18fda779021f34574c3a2f6df622d0d/research/littlewood-gilbreath-cap-ten-even-carry-and-31-gap-wheel.md) and the [even carry reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/3503286cd11d72479f6b7819bc974a4e87fa78df/abstract-concepts/gilbreath-cap-ten-even-apex-finite-carry.md) imply that death beyond 31 cannot leave a height-two apex on a prime window above 17. Here is the exact boundary calculation at death **31**, not a bound at earlier deaths.

**Result.** For consecutive primes starting above 19 at gap cap ten, if parity first dies at depth 31 and the apex is 2, the window has at most 40 gaps. The full wheel condition gives exactly 20 eligible half-gap words: two at each width 32 through 40 except four at width 37. All 20 words are admissible modulo every prime. Thus 40 is a sharp local bound; realization by consecutive primes is conditional on Dickson's conjecture, not proved.

## Why enumerating marked cores exhausts the case

At death 31, row 30 is all odd. Apart from the two shallow rows, the cap is 3. Consequently the apex is twice the XOR of the marked height-three cells on row 30, at positions j that are submasks of n−31 for n input gaps. An apex 2 has at least one such cell. Its ancestor is a 31-gap pentagon core: neighboring half gaps differ by 1 or 4, and the core's parity apex is odd. This is the [pentagon decomposition](https://github.com/eliottcassidy2000/math/blob/a46199319097453b6469cd939ae9a0ba72e15fad/research/hadamard-gilbreath-cap-eight-gate-and-cap-ten-pentagon.md).

Given the 31 parity bits of the core, the parity of every other half gap is forced. Over F₂, every coefficient of Δ^31 is 1; the next bit is therefore the XOR of the 31 known bits. Reversing the recurrence also works. Equivalently, repeat the 32-bit block formed by appending the XOR of the first 31 bits. The selected odd core ensures that death cannot occur earlier. This lets us grow a bounded search from the named core in both directions instead of searching arbitrary cap-ten windows.

## Exact census

On the wheel through 17 there are four rooted residue paths of width 31 with an odd pentagon apex. Lifting their starts mod 19 leaves two. Enumerate each legal extension obeying its forced parity. Their maximum combined width is 40. For each extension apply the marked XOR: at each marked position of a preceding odd row, the height is 3 exactly when its 31-gap cone is pentagonal. Deduplicate the resulting words, including reversal as a separate word. All survivors pass the remaining endpoint residue tests (23,29,31,37,41); larger primes cannot exhaust their at most 41 labels.

Here is one maximal word (each digit is one half gap):
```
4323454542154545451515451515432123454543
```
Its reversal is the other maximal word. The finite computation places no primality or consecutiveness requirement beyond the wheel. Under Dickson, each admissible word can be realized as consecutive primes: choose a different auxiliary prime larger than the span for each unmarked position, impose a CRT class making that position divisible by its prime, and apply Dickson to the marked shifts in the resulting progression. An auxiliary prime never divides a marked shift, and the remaining primes see the original admissible tuple translated and permuted.

Replay (use a standard JavaScript engine):
```js
const W=510510, Q=[2,3,5,7,11,13,17], good=(x,P)=>P.every(p=>x%p);
const edge=(x,y)=>[1,4].includes(Math.abs(x-y));
const d=31, cores=[];
function walk(r,x,a) {
  if(a.length===d){
    if(a.reduce((s,h,i)=>s^((i%2===0)?h&1:0),0))cores.push([r,x,a.slice()]);
    return;
  }
  for(let h=1;h<=5;h++)if(good(x+2*h,Q)&&(!a.length||edge(h,a.at(-1)))){
    a.push(h);walk(r,x+2*h,a);a.pop();
  }
}
for(let r=0;r<W;r++)if(good(r,Q))walk(r,r,[]);
let lifts=0,max=0,words=new Set();
for(const [r,t,a] of cores){
  const p=a.map(h=>h&1);p.push(p.reduce((x,y)=>x^y));const bit=j=>p[((j%32)+32)%32];
  for(let k=0;k<19;k++){
    let x=r+k*W, y=x, ok=!!(y%19);
    for(const h of a){y+=2*h;ok&&=!!(y%19);}
    if(!ok)continue;
    lifts++;
    const L=[],R=[];
    function ext(z,b,dir){
      if(b.length>10)throw Error("unexpected long side");
      (dir===1?R:L).push(b.slice());
      const i=dir===1?d+b.length:-1-b.length;
      for(let h=1;h<=5;h++)if((h&1)===bit(i)&&good(z+dir*2*h,[...Q,19])){
        b.push(h);ext(z+dir*2*h,b,dir);b.pop();
      }
    }
    ext(x,[],-1);ext(y,[],1);
    for(const l of L)for(const h of R){
      const b=l.slice().reverse().concat(a,h), m=b.length-d;
      if(!m)continue;
      max=Math.max(max,b.length);
      let hit=0;
      for(let j=m;;j=(j-1)&m){
        let mark=1;
        for(let i=j+1;i<j+d;i++)mark&=+edge(b[i-1],b[i]);
        hit^=mark;if(!j)break;
      }
      if(hit)words.add(b.join(""));
    }
  }
}
let counts={};
for(const w of words){
  let off=[0];for(const h of w)off.push(off.at(-1)+2*Number(h));
  let a=Array.from(w,Number), first=-1;
  for(let j=0;a.length;j++){
    if(first<0&&a.every(h=>h%2===0))first=j;
    if(a.length===1)break;
    a=a.slice(1).map((h,i)=>Math.abs(h-a[i]));
  }
  if(first!==31||a[0]!==2)throw Error(w);
  for(const p of [...Q,19,23,29,31,37,41])
    if(new Set(off.map(x=>x%p)).size===p)throw Error([w,p]);
  counts[w.length]=(counts[w.length]??0)+1;
}
if(cores.length!==4||lifts!==2||max!==40||words.size!==20)throw Error("census");
for(let n=32;n<=40;n++)if(counts[n]!== (n===37?4:2))throw Error(counts);
```
