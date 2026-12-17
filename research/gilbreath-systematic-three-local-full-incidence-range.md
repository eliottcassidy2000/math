# Sharp three-local budget throughout the incidence range

For all m≥1 and 1≤k≤ceil(m/3), the optimal number of fixed systematic XOR reads of fan-in at most three and distance k+1 is **m+ceil(km/3)**. Extra copies of reads are allowed, counting each report separately. This is the exact fault budget for classification whenever every nonzero binary difference crosses between classes somewhere (in particular if the passing set has odd size). It does not locate prime-tape tolls.

The singleton lower bound prices k extra incidences per flag. The [composite and one-deletion construction](https://github.com/eliottcassidy2000/math/blob/6a3bca087f0fd678e4e1bcb8a61011f80b0cd12e/research/gilbreath-three-local-cyclic-composite-and-one-flag-deletion.md) gives equality for m=3q and 3q−1; the [two-deletion construction](https://github.com/eliottcassidy2000/math/blob/cac9292e3e602e828871a12d8f2f2948ac8ef4da/research/gilbreath-three-local-two-flag-deletion-sharp-budget.md) gives it for m=3q−2 and k≥9. At k=1, partition into sets of size at most three. This leaves m=3q−2 and 2≤k≤8. Write q=q0+kt with k≤q0<2k. The 35 marked fixtures below cover every (q0,k), and a disjoint union with t copies of the 3k-flag degree-k optimum covers every larger q. Adding multiples of 3k makes the ceiling of the incidence bound add exactly; the minimum distance of disjoint codes is the smaller distance.

All fixtures except (m,k)=(4,2) are linear: each flag has k extra incidences, and no pair lies in two extra checks. For any input difference of weight s≤k, parity checks lose at most s(s−1) from the raw ks incidences. With direct reads the received weight is at least s(k+2−s)≥k+1; larger s is covered by direct reads alone. The 4-flag bank is three triples all through the same pivot. It has a repeated pair but the pivot has one *extra* incidence: a pair including it gives received weight three, all other pairs give weight four, and singleton and larger supports are immediate. The verification below checks all 15 nonzero inputs of this exception.

As examples, distance nine needs **81** reads on 22 flags and **92** on 25 flags, solving the two-deletion residue at the next menu scales as well. The finite seeds plus disjoint-union operation give an infinite construction, not an asymptotic cutoff requiring further searches.

The difference between exact degree inventories and exact distance echoes the [period-37 literal wires](https://github.com/eliottcassidy2000/math/blob/eb9a07777485472b2672433070e1b1de1053e1f5/research/gilbreath-period37-hidden-frame-noisy-permuted-wires.md), the [one-bit overlap transfer in mixed logarithmic grades](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6a7f6b1effeb359fe8a372c4062cdf411ba80484/research/project03-generic-mixed-grade-quotient-complete-torsion.md), and [localized Gilbreath physical graphic sums](https://github.com/eliottcassidy2000/math/blob/6263f5d2c1e95c35f5657d1188fbbde613030a7b/research/gilbreath-prime2-physical-deficit-graphic-sum.md): regular local counts and the actual shared addresses are separate requirements.

## Explicit certificates and exact verification

One alphanumeric character denotes one named flag; periods delimit XOR queries. These are certificates, not claims about how a search terminates.

```js
const fixtures = `
4,2:012.013.023
7,2:35.026.456.013.412
7,3:364.420.061.265.053.541.132
10,3:217.576.203.942.463.319.051.859.806.478
13,3:6a4.804.c5b.a58.091.798.712.296.16b.ca0.357.c32.b34
10,4:98.62.963.734.567.508.094.159.532.718.824.416.103.027
13,4:04.37.16b.8b9.1c2.25b.9ac.509.a32.c84.c60.817.194.538.5a6.b30.74a.726
16,4:23.8c.076.47c.98a.2ce.5fb.6d9.e0b.163.dab.f20.71e.354.fea.862.41a.f87.5cd.951.9b4.03d
19,4:dg.ae.96h.c51.bef.aih.93c.ac7.278.c6b.4g5.05e.i2b.b53.17g.89d.04a.1i6.8eg.09f.h23.d7f.80i.hf4.d31.642
13,5:30.293.9c0.613.704.0ab.462.76b.1c4.79a.c3a.65a.b54.b89.287.834.519.5c7.8a1.250.68c.12b
16,5:dc.6a4.485.172.165.4f0.0ca.3a8.e7d.6bc.028.d5f.39f.41d.2af.2e3.5eb.3b0.8b7.697.573.1c9.fb1.ea9.89d.c42.0e6
19,5:5c.gbe.860.76i.i82.c1h.a9f.36d.857.4fh.ce6.4bc.8de.f20.4gd.ea3.a47.d7b.b81.fe1.bhi.29g.50i.940.3h7.fcg.aid.235.12a.961.5h9.30g
22,5:i2.dch.42a.2ck.316.6ej.del.al3.i7j.78c.ifh.76l.ec5.05d.jh1.abj.398.f9e.710.gc4.7e3.f8d.0bg.032.akg.640.dj4.ig5.8a5.5bk.9h2.flk.4bh.1fg.i8l.6b9.k91
25,5:ef.8bh.085.om8.b51.g1n.k63.6ja.1ck.95o.flb.5fj.jbk.ca7.29j.c3l.cn6.8i6.42m.4od.146.4f7.chm.3j7.kha.5ld.0i9.lh9.de0.h3g.7d2.img.84a.dni.0af.o2n.n30.e7g.okl.em9.e1i.2gb
16,6:73f.751.d9e.819.2b4.2a3.f8b.03e.276.0d7.684.d38.2e8.a7b.acd.db1.f21.a49.45e.c31.cf4.d25.6f9.593.ec7.b9c.ea6.508.401.a0f.b60.c56
19,6:b6a.629.ca0.3f9.a27.658.gbf.1c2.4ih.57b.0i2.459.ha8.f28.ig3.53c.1h3.9e0.h97.hcf.1f5.6e3.ci7.dfi.0g6.g48.b41.d67.g1d.8be.d89.h0b.eai.701.d34.24e.d5a.cge
22,6:fe2.6if.6kj.2i0.i15.7i3.08a.7l5.9ec.5h6.l4f.c4k.427.j3a.7h9.4e8.a26.gki.5fb.8fg.h4g.0c6.6l9.lk2.gdc.k3e.7ca.gb7.jd8.h0j.b41.bh3.eh1.dk0.213.lbj.583.cb8.i9a.dal.d9f.ed5.910.gj1
25,6:3di.7oa.lm8.83h.n34.85g.4jk.d1a.bhd.0mo.6f2.djc.0c1.cn8.6ij.no6.2an.ko5.m9n.fk1.fg9.e2k.5jl.ge6.ecb.eh4.0le.cf7.724.igc.b93.23o.7lb.i40.8d0.l36.g0k.bmi.ho9.fhl.192.m5h.15i.7jg.fd5.a94.mae.k7n.a68.j1b
28,6:f18.mf2.ild.aqc.ok4.9pc.pei.2oa.2gl.j96.3k6.2i3.0ja.n28.an3.oib.m86.80d.p7o.14b.g73.prj.mh4.br6.ln4.1d9.bjf.0g9.lhf.8jq.b50.qle.03o.7rn.dea.hgb.0kn.qpm.j53.irg.6g5.15l.h1c.q4d.khe.i1k.q9k.fp5.a7f.6en.7cm.9mr.cro.d5h.8c4.e27
31,6:f02.lf9.mcs.usa.pt9.ean.t8q.rm8.n8s.ht4.6de.9n7.ob5.i1e.gju.i53.lq2.lou.k4r.kat.3a7.ltj.pnc.c4e.kfe.jd8.k6j.k19.hur.9rb.5me.gi2.1hp.2pb.jb3.2n6.k5d.qmo.och.f1m.sop.rtd.f6h.pia.bqc.s74.0o8.idu.1qg.u14.h27.l8b.9g3.364.c0j.705.gm0.a6g.7df.sqi.5ln.r30
19,7:43.h0.hg1.bg3.c20.593.125.i9c.8d3.248.bdc.d69.e17.2df.iab.f50.4i0.94b.ah8.dh4.f73.780.97a.9e8.e63.2ag.1f4.c5g.109.16c.i56.60a.5b7.b2e.id1.f8i.eih.g47.eca.68g.egf.7h2.ch3.5da.bf6
22,7:57.j3.dg5.h96.5ah.lja.e61.lf5.91l.j65.kh0.3f4.gbf.jcd.g7e.9jf.j87.k17.18b.bda.klg.467.dif.7f0.il0.8hi.d3h.ce2.42i.62d.3ga.1ci.4ch.a04.ke3.bcl.6k8.792.08e.c60.b3i.9ei.123.kd9.9g4.458.2ak.acf.bje.1gh.28l.5b0
25,7:71.ho.fhb.38a.e7b.5lk.gk8.jga.97k.9h6.7gh.16n.30i.06f.nmf.nc8.gb4.32g.5m2.iej.efg.9af.odk.e1l.n50.jc4.b6j.8h4.4k2.856.gml.7cm.394.e62.208.bm9.04l.eo0.5a7.ki1.il9.dm8.o12.lcf.3c5.la6.j1d.hkc.h3d.o3j.5j9.0a1.abn.bdi.mio.ced.2dn.fo7.in4
28,7:jf.bm.6kj.krq.01b.58h.3ra.rdj.d5b.nop.aj7.8f7.761.glr.g3j.l6b.9eb.qia.182.ofg.bio.r86.7kc.a02.de7.eah.fnk.46f.hc6.qdn.3p2.m8g.qcp.en4.cgi.7lq.4lk.ek1.doa.c9a.9f3.qmj.moh.n60.m37.hk3.l5m.5g2.l8p.50o.hdi.ce3.2nj.irf.pg0.m40.ep5.4p1.92h.1i9.09q.cd1.o9l.8ni.2b4.4r5
31,7:q5.ur.6ie.8ma.dgk.qsh.u2b.860.r0j.7mo.ci5.pte.sar.k85.bsg.8p3.otj.6lk.9mj.dn6.nqg.n1a.rp9.si8.f9d.79l.gtu.1uf.pb0.3cd.ro3.4qr.9q0.kfh.t6a.31h.cjb.mk4.l5f.72t.239.3j5.fn2.do8.mue.cfa.ibh.jhg.kun.i07.ga9.q37.cth.eog.i2m.po1.re1.1d2.ql2.uso.ip4.84c.6j7.b64.4ld.e0h.sl1.ake.5n4.nlt.c0s.fb7.p5m
34,7:gx.sb.rde.wkn.4mj.dks.mxo.j1b.8cj.6rq.7a2.mbp.rg2.c9w.cgf.p2l.lk7.q5h.05l.5di.3ab.9nq.1m3.ruv.7nu.jip.w02.vo9.wtj.qx1.3j2.uaj.i4w.i90.5k2.tx9.frl.okh.i3q.vh6.3fv.uwx.e43.ctn.ot0.kum.fb0.t81.5rx.nas.g93.4df.84n.wgp.e6s.rnh.v17.tsq.4hc.eai.a1p.lxe.obc.5fo.egv.dh8.sc7.btd.6pu.9m2.lmv.hlu.7eq.fi8.67o.ps5.608.g40.d61.8ka
37,7:jq.79.mw7.bea.a13.0lg.xvf.mve.sp0.wgu.k2g.2ez.hyc.xle.69f.5ta.8rq.s4v.y3t.nhq.tAx.1y2.2oa.mk8.dA7.0Aa.oAn.zcl.odp.b7s.01j.06x.5rs.g53.t8c.ibd.x94.5ho.vut.i8h.9au.bog.edy.ay6.l6v.ixw.b8f.ijz.thr.qok.rAz.bqw.c1k.rnw.w6d.mn0.174.5e8.ov3.vip.5kn.n3j.1hf.w9p.kzu.p16.rlj.u2h.jm9.425.9ds.usq.376.4fA.7zq.jyg.m4c.3bl.zsf.rfg.pyk.uim.2c0.iAc.pxn.8ld.te4
22,8:gc.0hl.3dl.bj6.307.e29.5fl.fgd.461.d1b.8cf.e6f.5dj.52g.de7.751.ag4.k69.54k.c0k.c2l.j8h.h4e.0bi.23j.4li.ih6.934.ijf.1gi.7l6.87g.d9c.5a6.b9f.2k8.e8l.i7k.afk.9g0.d8a.3kb.2dh.i2a.ach.0j4.10e.4bc.a7b.j9a.hf7.egb.53h.138.3ie.k1l.958.206.jc1
25,8:o7.g29.8ag.k63.d94.n5f.odk.e3c.hcl.jm8.6m7.d50.04n.1l7.0m3.10f.nea.d83.hd2.2l8.gj5.512.hig.flk.64e.b1d.n3l.ad6.jed.el9.eb7.9oc.74h.3ab.h1e.4bm.6ng.13o.gfc.907.bhn.569.k80.9ja.2a7.2fj.5cm.fmh.4li.i6j.inm.ac0.c18.bfi.ohj.bgk.k1m.jcn.f4o.42k.g0l.73i.5o8.i5a.2o6.8b9.kie
28,8:mf.812.7gj.nlj.jah.b94.gl8.pod.n80.b2d.4gc.fa6.a4k.48r.i4n.rm1.h9o.fo2.704.2c7.p53.eq1.c89.mi2.orj.iad.he4.i8p.o1c.95m.51l.7pq.50f.6jb.lao.amq.crb.o7e.3fe.fgq.46m.nkd.qb0.3qh.683.kgm.en5.k5h.6ih.6g1.ae8.ql2.9dq.nrp.p9j.30r.bil.1bn.d5g.6ke.10k.hn7.mc3.j3d.lcf.er2.i3g.7rl.0hp.kjc.oi5.97k.6d0.bpf.29a
31,8:3a.l86.f4t.35m.lo5.pet.rd1.egu.i8q.ai7.im2.jtk.0oc.i95.gd6.h06.7g8.il1.3jo.7q4.16t.b6a.b93.kph.sk1.hgb.07u.ear.4mn.lrh.mjr.0jf.248.rs9.gpo.pbl.a0k.0b4.dsj.n83.6ku.qsh.cr4.d4e.trb.9da.u5t.6ji.9qk.6qe.amh.3fd.oiu.h7e.c3q.an2.45p.n9t.st8.k27.nic.m9o.71o.mec.sn5.57c.glc.9lf.nb1.2uf.fgk.20q.12h.esf.qpd.rpf.d8o.jup.lnj.cu8.s3g.5b2.1m0
34,8:br.u3v.cvk.hbt.7hn.o2n.nm0.grh.spd.eil.1cr.l40.kw1.emo.isu.j45.kt2.8i4.wqm.aws.9b4.3xl.1pu.fmg.mu7.6u2.ve7.ac4.h56.gen.eb0.bqs.8sl.ajh.7c8.j0w.nxd.jov.fd5.95o.tf8.rfs.5qv.ejc.6xp.7at.aqp.pih.r8e.3a5.rt3.lqo.ncf.6nt.k0o.2bp.xki.w6g.uoh.f92.9q1.vit.wbf.73g.d07.lc6.d1a.9m3.h0v.s27.4kn.ji2.jm8.9k6.6fo.dc9.v1x.s03.xr5.dlm.dgb.8xq.axu.1gt.138.i5w.lpk.jr9.2gq.u4e.pw4
37,8:24.8ei.2w7.7x8.tjg.9by.dl6.m6n.e6A.4cz.gAu.m75.uc7.92j.0nA.keb.zu5.whu.1nr.rl9.pzt.qt0.y61.i5f.kaz.ida.90s.kmt.7p3.g0m.lwn.hbA.9ah.gfl.yiq.2z8.jcy.1qa.s64.cqk.wtv.c0o.m2x.0hf.o5h.30y.vgr.qp6.dgy.js5.yu4.g86.rqh.4e7.rzm.79i.p2v.1wx.k9A.i1u.v5b.xvf.2kn.dj1.jAp.8ju.8ly.lsv.n7h.tua.o48.3cl.1cm.xpk.Aod.sqf.af3.3vi.4xb.wkd.r2b.nec.oil.jeo.tn3.otb.54r.fzd.9pd.spr.qw3.e1h.bfm.voa.ge5.sx3.x6a.w80.Asz
40,8:c0.0wa.oax.zas.D0f.taB.n0t.vsi.0sr.biA.8b6.pb4.Aga.1mr.s8B.Cbh.dpj.x5g.jc5.7uj.2iu.e7D.hvm.e4d.xnm.kDq.C2l.of5.z7f.1tz.qdm.rz9.fmu.n1b.A7w.wdt.DiC.q5y.Bxy.Ahl.7k5.qrg.xp8.fey.o9b.pwl.sDh.7ca.fwv.veu.2da.oe2.ge3.ay1.cfC.9tC.17l.m07.8zq.z6A.1oc.t4v.oln.w3x.ryj.i4q.s2q.sjb.qu3.e8k.nhg.r3k.bdl.rpA.x06.3n4.hjt.w58.oCA.2cv.xez.C6n.42k.dcr.9jB.Bfk.59m.69d.p6y.B6h.hip.i31.lDj.BvD.mic.Dt6.kp9.BAn.g8o.g2w.zlu.5v3.4y0.gu1.s94.yku.3C8
43,8:t2.imy.n45.rw7.DAp.evG.tA4.0jd.4CB.vjs.kjc.qgi.bFh.1sh.cgy.Bcb.n0m.r56.xeE.4km.azj.wGF.AyG.8Az.l2k.bp3.EB6.6mD.yp2.sre.Ebg.AFq.gv1.8Bt.l9E.tvq.nf3.8fm.61l.fdz.f29.3Fd.bCG.6Gu.awe.rnt.03G.7h5.0iv.2ec.cF7.rlb.pEj.z42.ip9.wg2.oBl.3As.o9t.87G.4l0.98k.eu1.hw8.r3D.nhx.0go.huz.ub7.aDg.ba5.oEA.rki.fu0.xoF.mhB.d9r.Dqz.uvx.y1E.gsm.C08.oqy.atd.ilC.i2d.wx6.v3B.9qa.xDk.ncA.Fme.upq.kyn.fsy.Diu.w39.jxC.DsB.d4w.zcG.5zs.7Cv.j5t.lxa.oj7.cq1.Ce5.o18.4hf.1an.pf7.kE5.C6d.pF6
`;
const alphabet = "0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ";
const rows = fixtures.trim().split("\n").map(line=>{
 const [tag,body]=line.split(":");return [...tag.split(",").map(Number),body.split(".").map(s=>[...s].map(c=>alphabet.indexOf(c)))];
});
for(let k=2;k<=8;k++)for(let q=k;q<2*k;q++){
 const m=3*q-2, candidates=rows.filter(x=>x[0]===m&&x[1]===k);
 if(candidates.length!==1)throw [m,k,"fixture"];
 const A=candidates[0][2],deg=Array(m).fill(0),pairs=new Set;
 if(A.length!==Math.ceil(m*k/3))throw [m,k,"budget"];
 for(const R of A){
  if(R.length>3||new Set(R).size!==R.length)throw [m,k,"fan-in"];
  for(const x of R){if(x<0||x>=m)throw [m,k,"address"];deg[x]++}
  if(m===4&&k===2)continue;
  for(let i=0;i<R.length;i++)for(let j=0;j<i;j++){
   const a=Math.min(R[i],R[j])*m+Math.max(R[i],R[j]);
   if(pairs.has(a))throw [m,k,"repeated pair"];pairs.add(a);
  }
 }
 if(m===4&&k===2){
  for(let w=1;w<16;w++){
   let d=0;for(let x=0;x<4;x++)d+=w>>x&1;
   for(const R of A)d+=R.reduce((a,x)=>a^(w>>x&1),0);
   if(d<3)throw [m,k,w,"distance"];
  }
 }else if(deg.some(x=>x!==k))throw [m,k,"degree"];
}
if(rows.length!==35)throw Error("count");
console.log(rows.length);
```
