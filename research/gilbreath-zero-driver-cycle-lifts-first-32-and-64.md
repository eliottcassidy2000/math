# Lift periodic fold orbits without enumerating transient states

At zero boundary, a time step is x'_i=|x_i−x_(i−1)|, with x_0=0 and indices increasing away from the driver. The [integer period lemma](https://github.com/eliottcassidy2000/math/blob/4d8130a02a7ae266a797877bb1d37f64c430a9f7/research/ramanujan_gilbreath_zero_driver_fourth_fold_no_doubling_20261213.md) says a periodic orbit may double when one column is appended, except that width four cannot double. The [independent small-cap census](https://github.com/eliottcassidy2000/math/blob/7acd023d7aa9db25566f7bb66eb25ff47cf09c37/research/gilbreath_zero_driver_integer_period_and_sharp_compression_20261213.md) finds the unique width-six period-16 orbit at cap eight. This note turns the one-dimensional return map into an exact lift algorithm and finds sharp new period thresholds.

**Results.** Width seven has maximum period 32, and cap **11** is the least integer cap attaining it. Width eight has maximum period 64, and cap **27** is the least cap attaining it. At the threshold cap there is exactly **one** such orbit up to time phase in each case:
```
cap 11, width 7: (11,0,0,9,2,0,2),    integer period 32, parity period 8
cap 27, width 8: (27,0,0,22,5,1,7,1), integer period 64, parity period 8
```
The lower-cap exclusions and uniqueness at the thresholds are exact finite results. The all-cap ceilings at these widths are analytic: width four has period dividing four, and each added column at most doubles.

## The periodic-fiber interval

Choose one time section of a prefix orbit of least period P. Its last-column heights y_0,…,y_(P−1) drive the appended column, so let F=T_(y_(P−1))∘⋯∘T_(y_0) on {0,…,H}, with T_b(x)=|x−b|. F and F² are 1-Lipschitz. Every cycle of F has length ≤2: on each finite cycle no distance can shrink (it would never recover on the round trip); every isometry of a finite line set is identity or reversal. Thus its periodic points are precisely the integers with F²(x)−x=0. The latter function is nonincreasing, is nonnegative at 0 and nonpositive at H, and has at least one zero by existence of a finite orbit. Find its first and last zero by binary search. The entire periodic fiber is the one integer interval between them.

On that interval F must preserve all distances because F² is the identity there. Either it fixes every point, yielding one period-P lift per point, or it reverses the interval. In the latter case every swapped pair yields one period-2P lift and a central fixed point, if there is one, yields one period-P lift. Two points in a swapped pair describe the same time orbit at section times P apart. No distinct prefix orbits or different such pairs can project to the same full orbit. Starting with a zero boundary, recursively taking one time section per orbit therefore counts each full-width orbit exactly once. No transient prefix or transient appended starting height needs to be stored. Per input orbit, the endpoints require O(P log(H+1)) primitive absolute differences, and outputting each complete marked waveform costs O(P). One can count the last set of lifts directly from the interval and its orientation without expanding waveforms.

For the width-seven threshold, the 16-step return over prefix (11,0,0,9,2,0) has periodic fiber [2,4], reflecting 2↔4 and fixing 3. For the width-eight threshold, the 32-step return over prefix (27,0,0,22,5,1,7) has periodic fiber [1,3], reflecting 1↔3 and fixing 2. These are literal integer marks at the chosen section. Parity alone forgets most of the length in both examples. At cap 10 the width-seven doubling is absent, and at cap 26 the width-eight doubling is absent. Those two upper finite censuses exclude all smaller caps by containment; at 11 and 27 the lift counts above give uniqueness. The same mechanism sees one width-eight period-32 orbit at cap 10 and none at cap 9.

## Broader use and limits

For actual capped zero runs this gives the eventual period and the number of periodic fibers, but not the longest transient before that phase. The latter still needs the exact compression test in the [cap-five neutral clock](https://github.com/eliottcassidy2000/math/commit/833fa152317efb07ce17a93719b889581cc4745b). Compare the [marked attachment module](https://github.com/eliottcassidy2000/math/commit/d039613ec61fed6e07aebc875cedbb6638790e16), where unrooting loses which chart gave a state, and the [knight-tour ghost census](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT.md), where a global orbit does not follow from its local projection. Here the fiber can actually be reconstructed because the return is nonexpansive on a line. No zero-run occurrence on consecutive prime gaps is implied.

## Replay: independent small exhaustive tests and threshold search

```js
function lift(H,C){
 const D=[];
 for(const {w,x} of C){
  const L=w.length,ret=s=>{for(const v of w)s=Math.abs(s-v);return s;},g=s=>ret(ret(s))-s;
  let a=0,b=H;while(a<b){const c=(a+b)>>1;if(g(c)<=0)b=c;else a=c+1;}const lo=a;
  a=0;b=H;while(a<b){const c=(a+b+1)>>1;if(g(c)>=0)a=c;else b=c-1;}const hi=a;
  if(lo>hi||g(lo)!==0||g(hi)!==0)throw Error("no fixed integer");
  for(let s=lo;s<=hi;s++){
   const y=ret(s);
   if(y<s)continue;
   const P=y===s?L:2*L,nw=[],nx=[...x,s];
   let h=s;for(let k=0;k<P;k++){nw.push(h);h=Math.abs(h-w[k%L]);}if(h!==s)throw Error("closure");
   D.push({w:nw,x:nx});
  }
 }
 return D;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const f=x=>x.map((h,i)=>Math.abs(h-(x[i-1]??0)));
function period(x){let y=f(x),k=1;while(String(x)!==String(y)){k++;y=f(y);if(k>1024)throw Error("bad");}return k;}

function full(H,r){
 const B=H+1,N=B**r,seen=new Int32Array(N),finished=new Uint8Array(N);
 const hist={};function step(y){let p=0,code=0,s=1;for(let j=0;j<r;j++){const x=y%B;y=(y-x)/B;code+=Math.abs(x-p)*s;s*=B;p=x;}return code;}
 for(let x=0;x<N;x++){
 if(finished[x])continue;
 let v=x;const path=[];
 while(!finished[v]&&!seen[v]){seen[v]=path.length+1;path.push(v);v=step(v);}
 if(!finished[v]){const L=path.length-seen[v]+1;hist[L]=(hist[L]??0)+1;}
 for(const a of path){finished[a]=1;seen[a]=0;}
 }
 return hist;
}
let test=0;
for(let H=1;H<=4;H++){
 let C=[{w:[0],x:[]}];
 for(let r=1;r<=6;r++){
  C=lift(H,C);let hist={};for(const {w} of C)hist[w.length]=(hist[w.length]??0)+1;
  if(JSON.stringify(full(H,r))!==JSON.stringify(hist))throw Error([H,r,hist,full(H,r)]);
  test++;
 }
}

function census(H,r){
 let C=[{w:[0],x:[]}];
 for(let j=1;j<r;j++)C=lift(H,C);
 const longest=2**(r-2);
 return lift(H,C.filter(y=>y.w.length===longest/2)).filter(y=>y.w.length===longest);
}
for(const [r,H,p] of [[7,11,32],[8,27,64]]){
 if(census(H-1,r).length)throw Error("lower cap");
 const y=census(H,r);
 if(y.length!==1||period(y[0].x)!==p||period(y[0].x.map(x=>x%2))!==8)throw Error("threshold");
 console.log({r,H,p,state:y[0].x});
}
```
