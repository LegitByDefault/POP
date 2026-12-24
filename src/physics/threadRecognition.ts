import * as THREE from 'three';

export type ThreadCandidate = {
  axis: 'x'|'y'|'z';
  majorDiameter: number;
  minorDiameter: number;
  pitch: number;
  turns: number;
  confidence: number;
  handedness: 'unknown';
  gender: 'male'|'female'|'unknown';
  axialStart: number;
  axialEnd: number;
  evidence: string;
};

type Profile = {axis:'x'|'y'|'z';diameter:number;pitch:number;turns:number;confidence:number};

/**
 * Conservative mesh-only screening for repeated axial thread crests.
 * This is deliberately a candidate detector, not a thread-standard certification:
 * triangulated meshes do not preserve the analytic B-rep faces needed to prove
 * thread form, nominal diameter, or handedness.
 */
export function detectThreadCandidates(root:THREE.Object3D):ThreadCandidate[] {
  root.updateWorldMatrix(true,true);
  const found:ThreadCandidate[]=[];
  root.traverse(object=>{
    if(!(object instanceof THREE.Mesh))return;
    const position=object.geometry.getAttribute('position');
    if(!position||position.count<300)return;
    const box=new THREE.Box3().setFromObject(object);
    const size=box.getSize(new THREE.Vector3());
    const axes:('x'|'y'|'z')[]=['x','y','z'];
    const axis=axes.sort((a,b)=>size.getComponent('xyz'.indexOf(b))-size.getComponent('xyz'.indexOf(a)))[0];
    const ai='xyz'.indexOf(axis),radialAxes=[0,1,2].filter(i=>i!==ai);
    const min=box.min.getComponent(ai),span=size.getComponent(ai);
    if(!(span>0))return;
    const bins=256,low=Array(bins).fill(Infinity),high=Array(bins).fill(-Infinity);
    const center=box.getCenter(new THREE.Vector3());
    const vertex=new THREE.Vector3();
    for(let i=0;i<position.count;i++){
      vertex.fromBufferAttribute(position,i).applyMatrix4(object.matrixWorld);
      const t=(vertex.getComponent(ai)-min)/span;
      const bin=Math.min(bins-1,Math.max(0,Math.floor(t*bins)));
      const a=vertex.getComponent(radialAxes[0])-center.getComponent(radialAxes[0]);
      const b=vertex.getComponent(radialAxes[1])-center.getComponent(radialAxes[1]);
      const radius=Math.hypot(a,b);
      low[bin]=Math.min(low[bin],radius);high[bin]=Math.max(high[bin],radius);
    }
    // Threaded bore surfaces usually contribute a repeating radial envelope.
    // Use whichever envelope has the larger periodic signal.
    for(const profile of [low,high]){
      const valid=profile.map(v=>Number.isFinite(v)?v:NaN);
      const finite=valid.filter(Number.isFinite);
      if(finite.length<bins*.65)continue;
      const fill=valid.map((v,i)=>Number.isFinite(v)?v:(valid.slice(0,i).reverse().find(Number.isFinite)??finite[0]));
      const mean=fill.reduce((a,b)=>a+b,0)/bins;
      const signal=fill.map(v=>v-mean);
      const variance=signal.reduce((a,b)=>a+b*b,0)/bins;
      if(variance<Math.pow(span*.00025,2))continue;
      let bestLag=0,best=-Infinity;
      for(let lag=3;lag<=Math.floor(bins/5);lag++){
        let sum=0,count=0;
        for(let i=0;i<bins-lag;i++){sum+=signal[i]*signal[i+lag];count++;}
        const corr=sum/Math.max(count,1)/variance;
        if(corr>best){best=corr;bestLag=lag;}
      }
      const pitch=span*bestLag/bins;
      const amplitude=Math.sqrt(variance),active=fill.map(v=>Math.abs(v-mean)>Math.max(amplitude*.24,span*1e-5));
      const first=active.findIndex(Boolean),last=active.lastIndexOf(true);
      if(first<0||last<first)continue;
      const axialStart=min+first*span/bins,axialEnd=min+(last+1)*span/bins,turns=(axialEnd-axialStart)/pitch;
      if(best<.34||turns<2.5||turns>100)continue;
      const envelopeDiameter=2*mean;
      if(!(envelopeDiameter>0))continue;
      // The outer envelope oscillates on external threads; the inner envelope
      // oscillates on internal bores. Keep the measured crest/root side as the
      // appropriate major or minor diameter instead of expanding both alike.
      const external=profile===high;
      const majorDiameter=external?envelopeDiameter:envelopeDiameter+pitch*.9;
      const minorDiameter=external?Math.max(envelopeDiameter-pitch*.9,envelopeDiameter*.65):envelopeDiameter;
      const candidate:Profile={axis,diameter:envelopeDiameter,pitch,turns,confidence:Math.min(.92,Math.max(0,(best-.25)/.7))};
      if(!found.some(item=>item.axis===candidate.axis&&Math.abs(item.pitch-candidate.pitch)<span/bins*2&&Math.abs(item.majorDiameter-majorDiameter)<span*.01)){
        found.push({axis,majorDiameter,minorDiameter,pitch,turns,confidence:candidate.confidence,handedness:'unknown',gender:external?'male':'female',axialStart,axialEnd,evidence:'Periodic outer radial envelope suggests an external thread; periodic inner radial envelope suggests an internal thread. Verify against source CAD or measured hardware.'});
      }
    }
  });
  return found.sort((a,b)=>b.confidence-a.confidence).slice(0,4);
}
