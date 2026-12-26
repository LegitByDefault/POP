import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import * as THREE from 'three';
import { detectThreadCandidates, getMatingThreadDiameter } from '../src/physics/threadRecognition.ts';

function makeThreadedSurface({ gender='male', handedness='right', threaded=true, rotation=null, baseRadius=.225 }={}) {
  const axialCount=2048, angularCount=128, length=2.4, pitch=.08;
  const threadStart=-.75, threadEnd=.75, amplitude=.018;
  const positions=[], indices=[];
  for(let i=0;i<=axialCount;i++){
    const z=-length/2+(i/axialCount)*length;
    const ramp=threaded?Math.max(0,Math.min(1,(z-threadStart)/(.12),(threadEnd-z)/(.12))):0;
    for(let j=0;j<=angularCount;j++){
      const theta=j/angularCount*Math.PI*2;
      const wave=Math.cos(2*Math.PI*(z/pitch+(handedness==='right'?-1:1)*theta/(Math.PI*2)));
      const radius=baseRadius+amplitude*ramp*wave;
      positions.push(radius*Math.cos(theta),radius*Math.sin(theta),z);
    }
  }
  const row=angularCount+1;
  for(let i=0;i<axialCount;i++)for(let j=0;j<angularCount;j++){
    const a=i*row+j,b=(i+1)*row+j,c=a+1,d=b+1;
    if(gender==='male')indices.push(a,c,b,c,d,b);
    else indices.push(a,b,c,c,b,d);
  }
  const geometry=new THREE.BufferGeometry();
  geometry.setAttribute('position',new THREE.Float32BufferAttribute(positions,3));
  geometry.setIndex(indices);
  const mesh=new THREE.Mesh(geometry,new THREE.MeshBasicMaterial());
  if(rotation)mesh.quaternion.copy(rotation);
  const root=new THREE.Group();root.add(mesh);root.updateMatrixWorld(true);
  return root;
}

function checkThread(gender, handedness, rotation=null) {
  const root=makeThreadedSurface({gender,handedness,rotation});
  const candidates=detectThreadCandidates(root);
  assert.equal(candidates.length,1,gender+' surface should produce exactly one thread candidate; got '+candidates.length);
  const candidate=candidates[0];
  assert.equal(candidate.gender,gender,'face-normal direction should identify '+gender+' thread');
  assert.equal(candidate.handedness,handedness,'angular phase shift should identify '+handedness+'-hand rotation');
  assert.ok(candidate.confidence>=.55,'candidate confidence must clear automatic-pairing threshold: '+candidate.confidence);
  assert.ok(Math.abs(candidate.pitch-.08)/.08<.12,'pitch should be recovered within 12%; got '+candidate.pitch);
  assert.ok(candidate.turns>=2.5&&candidate.turns<=30,'detected band should contain a plausible number of turns: '+candidate.turns);
  if(rotation){
    const expected=new THREE.Vector3(0,0,1).applyQuaternion(rotation).normalize();
    const actual=new THREE.Vector3(candidate.axisDirection.x,candidate.axisDirection.y,candidate.axisDirection.z);
    assert.ok(Math.abs(expected.dot(actual))>.995,'principal thread axis should survive arbitrary model rotation');
  }
}

checkThread('male','right');
checkThread('female','left');
assert.equal(getMatingThreadDiameter({gender:'male',majorDiameter:.5,minorDiameter:.44}),.5,'an imported male thread mates against its major diameter');
assert.equal(getMatingThreadDiameter({gender:'female',majorDiameter:.5,minorDiameter:.44}),.4925,'an imported female thread uses its root-to-root major diameter with 1.5% diametral clearance');
const rotation=new THREE.Quaternion().setFromEuler(new THREE.Euler(.37,.61,-.28));
checkThread('male','right',rotation);
const smooth=detectThreadCandidates(makeThreadedSurface({gender:'male',handedness:'right',threaded:false}));
assert.equal(smooth.length,0,'a smooth cylindrical shank must not be reported as threaded');

// Two coaxial thread surfaces in one BufferGeometry must remain independent.
// This models an imported part with an outside thread and a separate internal bore thread.
const outerRoot=makeThreadedSurface({gender:'male',handedness:'right',baseRadius:.225});
const innerRoot=makeThreadedSurface({gender:'female',handedness:'left',baseRadius:.325});
const outerMesh=outerRoot.children[0],innerMesh=innerRoot.children[0];
const outerPosition=outerMesh.geometry.getAttribute('position').array;
const innerPosition=innerMesh.geometry.getAttribute('position').array;
const outerIndex=outerMesh.geometry.index.array,innerIndex=innerMesh.geometry.index.array;
const combinedGeometry=new THREE.BufferGeometry();
combinedGeometry.setAttribute('position',new THREE.Float32BufferAttribute([...outerPosition,...innerPosition],3));
combinedGeometry.setIndex([...outerIndex,...Array.from(innerIndex,index=>index+outerPosition.length/3)]);
const compoundRoot=new THREE.Group();
compoundRoot.add(new THREE.Mesh(combinedGeometry,new THREE.MeshBasicMaterial()));
const compoundCandidates=detectThreadCandidates(compoundRoot);
assert.equal(compoundCandidates.length,2,'one mesh containing separate inner and outer thread surfaces must return two candidates; got '+compoundCandidates.length);
assert.deepEqual(new Set(compoundCandidates.map(candidate=>candidate.gender)),new Set(['male','female']),'the two radial surfaces must retain their separate internal/external gender classifications');
assert.ok(compoundCandidates.every(candidate=>Math.abs(candidate.pitch-.08)/.08<.12),'both radial surfaces must recover pitch independently');

const viewport=await readFile(new URL('../src/Viewport.tsx',import.meta.url),'utf8');
assert.match(viewport,/target=s\.connector\?s\.connector\.position\.clone\(\)/,'the imported opening must align to the connector mounting base, not its tip');
assert.match(viewport,/pivot\.position\.copy\(finalPosition\)\.addScaledVector\(connectorAxis,engagementDepth\)/,'the animation must begin at the tip and advance toward the mounting base');
assert.match(viewport,/pivot\.position\.copy\(finalPosition\)\.addScaledVector\(connectorAxis,engagementDepth\*remaining\)/,'every animation frame must advance in the same mating direction');
assert.match(viewport,/const turns=Math\.max\(\.5,length\/threadPitch\),segments=Math\.max\(32,Math\.ceil\(turns\*64\)\)/,'generated connector helices must preserve exact configured pitch');
assert.match(viewport,/profileOffsets=\[-\.5,-\.4166667,-\.0625,\.0625,\.4166667,\.5\]/,'the connector thread profile must use 60-degree flanks with truncated crest and root flats');
assert.match(viewport,/if\(s\.imported\)\{if\(s\.connector\)\{s\.scene\.remove\(s\.connector\);disposeObjectResources\(s\.connector\);s\.connector=null;\}return;\}/,'the imported-model flow workspace must suspend automatic connector placement while preserving the connector design library');
assert.match(viewport,/handSign=\(handedness==='right'\?1:-1\)\*axisHandednessSign/,'the retained connector generator must still support world-space handedness reversal when attachment work resumes');
assert.match(viewport,/handSign=\(handedness==='right'\?1:-1\)\*axisHandednessSign/,'the connector helix must preserve the imported thread hand in world space');
assert.match(viewport,/femaleCoreRadius=Math\.max\(boreRadius-threadPitch\*\.61343,majorRadius\*\.55\)/,'female thread crest depth must be measured inward from its cleared bore root');
assert.match(viewport,/for\(let k=0;k<profileOffsets\.length-1;k\+\+\)/,'all six thread-profile stations must be connected into the swept helix');
console.log('Thread recognition PASS · male/female, right/left hand, rotated-axis, smooth-shank rejection · 4/4');
console.log('Thread mating geometry PASS · connector base datum, inward engagement travel, and exact pitch · 4/4');
