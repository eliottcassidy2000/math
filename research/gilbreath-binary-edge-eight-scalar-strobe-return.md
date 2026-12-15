# Exact scalar return for the eighth binary spike column

The [edge-eight depth census](https://github.com/eliottcassidy2000/math/blob/7cd529dcfa92c8f92f08ca2930e7767d4d748df6/research/gilbreath_binary_edge_eight_exact_debt_through_128_20261215.md) can be reduced at every 16-step return to a scalar map driven by the first seven columns. Use the relative intercepts from that note. At time divisible by 16 let y be column 8, v_i be column 7 after i further steps, and h_i be the quiet binary inputs. Define A=sum(v[0..6]), K=A+v_7, L=sum(v[8..15]), B=sum(h[7..14]). Let J(y) be the seven successive absolute differences against v_0 through v_6. Then exactly
```
y_new = |K - L + B - A - J(y)|.
```
Column 8 is flat for the first eight rows and live for the next eight. Column 7 is live at rows 7 and 15 only. Thus column 8 at row 8 is v_7+h_7−J(y); in steps 8 through 14 it adds h_i−v_i, then folds against the live v_15. For y≥A the first seven folds subtract, giving J(y)=y−A. If y≥K−L+B as well, the return is y_new=y+L−K−B.

**Positive local drift.** Start columns 0 through 7 at (0,1,0,0,0,0,0,0), a state in the seven-edge invariant box, and use quiet input 1111110011111111. This gives K=0, L=13, B=7 and A≤20. For any initial y≥20 the eighth column increases by 6 but the deficit increases by just 2. Thus y−deficit increases by 4. The large-y joint inlet is not claimed reachable from a binary initial board. This is an obstruction to an unweighted monotonicity proof using only the seven-edge box; a sharper reachable set or a state-dependent potential could still prove the all-depth bound.

```js
const h=[..."1111110011111111"].map(Number), live=(q,t)=>(q&t)===q;
let e=[0,1,0,0,0,0,0,0,20], taps=[];
for(let t=0;t<16;t++){
  taps.push(e[7]);
  e=e.map((z,q)=>{
    if(!q)return 0;
    const w=z-e[q-1],a=live(q,t),b=live(q-1,t);
    return a===b?Math.abs(w):(a?w:-w)+h[t];
  });
}
const sum=a=>a.reduce((x,y)=>x+y,0);
const A=sum(taps.slice(0,7)),K=sum(taps.slice(0,8)),
 L=sum(taps.slice(8)),B=sum(h.slice(7,15));
if(K!==0||L!==13||B!==7||A>20||e[8]!==26||16-sum(h)!==2)throw Error("return");
```
