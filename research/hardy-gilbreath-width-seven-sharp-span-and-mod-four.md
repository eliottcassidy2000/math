# At width seven, span 63 is the first cubic-moment apex collision

This sharpens the size of the witness in the [width-seven moment result](https://github.com/eliottcassidy2000/math/blob/a458fae534b3b2b32998e796f7b9ef69b1b34f49/research/riemann-gilbreath-width-seven-unit-apex-three-moment-collision.md), allowing ties in the complete comparison tape as in [the width-five/six census](https://github.com/eliottcassidy2000/math/blob/e1956704f637a89c930e83fc6eb512dca7461033/research/heraclitus-gilbreath-moment-hierarchy-width-five-six.md). The inputs are integer cumulative offsets, not observed prime windows.

Pin the first offset after 0, the penultimate offset, and the span. The first three power sums and complete signed comparison tape, with zeros recorded, do not decide the apex. The least span is **63**; exactly two unordered pairs occur there and they are reflections of each other. One pair is

```
0  2  13  19  26  32  52  63
0  2  14  17  28  31  52  63
```

The four free offsets have power sums 90, 2230, 59400 in both rows. They are symmetric around 45/2: doubled deviations are ±19, ±7 and ±17, ±11, respectively. The equality rests on 19²+7²=17²+11²=410. Fourth sums are 1,664,434 and 1,660,114. The common tape is `+-+-+- / --0+- / 0-+- / ++- / +- / -`. Apices are 1 and 7.

## One fixed unit apex and distinct second binary digits

Scale all inner offsets by an integer M≥1, then use common span 62M+1 instead of 63M. For t in [62,63], before scaling, replace the final offset by t. The endpoint tapes are as above except the first template has final comparison zero at t=62. In any compatible weak sign chamber each node is an affine function of t: check this from the input row up, since a difference with the same weak sign at the two endpoints keeps it throughout. Thus the tape at t=62+1/M is exactly the displayed tape. The two endpoint apex pairs are (0,6) and (1,7), so the scaled apices are 1 and 6M+1. Any finite collection of odd moduli can divide an odd M, so all marked offsets, including pins, agree at those moduli. The apices differ mod 4 for odd M.

The identical parity is forced at width seven. Absolute difference is ordinary addition mod 2; from eight cumulative offsets the apex is the binomial row 7 applied mod 2. All its coefficients are 1, so the first moment determines apex parity, regardless of signs. This is the Rule 90 part of the observation problem, not the integer apex. The distinction persists even when the second binary digit is the only residue being asked for. Scaling by 2 to make all offsets even changes this binary claim to one about *normalized* differences. No actual consecutive-prime realization is asserted.

## Exact finite replay of the least span

At span ≤63, each of the four free offsets must lie between 2 and 61, and be strictly increasing. Group quartets by their first three sums. For every distinct pair in a bucket try every shared pair of exterior pins and span. No conditions beyond those recorded are used. The code does not assume symmetry of the quartets.

```js
const H=63, buckets=new Map();
for(let a=2;a<=H-5;a++)for(let b=a+1;b<=H-4;b++)
for(let c=b+1;c<=H-3;c++)for(let d=c+1;d<=H-2;d++){
  const key=[a+b+c+d,a*a+b*b+c*c+d*d,a**3+b**3+c**3+d**3].join(",");
  if(!buckets.has(key))buckets.set(key,[]);
  buckets.get(key).push([a,b,c,d]);
}
function obs(x){
  let y=x.slice(1).map((z,i)=>z-x[i]), tape="";
  while(y.length>1)y=y.slice(1).map((z,i)=>{
    let d=z-y[i];tape+="-0+"[Math.sign(d)+1];return Math.abs(d);
  });
  return [tape,y[0]];
}
const out=[];
for(const L of buckets.values())for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
  const a=L[i],b=L[j];
  for(let x=1;x<Math.min(a[0],b[0]);x++)
  for(let y=Math.max(a[3],b[3])+1;y<H;y++)
  for(let S=y+1;S<=H;S++){
    const u=[0,x,...a,y,S],v=[0,x,...b,y,S],U=obs(u),V=obs(v);
    if(U[0]===V[0]&&U[1]!==V[1])out.push([S,u,v,U[1],V[1]]);
  }
}
if(out.length!==2 || out.some(a=>a[0]!==63))throw Error(JSON.stringify(out));
console.log(JSON.stringify(out));
```
