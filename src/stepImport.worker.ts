import occtImportJs from '@sunbox/occt-import-js';
import wasmUrl from '@sunbox/occt-import-js/dist/occt-import-js.wasm?url';

type RequestMessage={buffer:ArrayBuffer};
let importer:Awaited<ReturnType<typeof occtImportJs>>|null=null;
let importerPromise:Promise<Awaited<ReturnType<typeof occtImportJs>>>|null=null;

self.onmessage=async(event:MessageEvent<RequestMessage>)=>{
 try{
  const buffer=event.data.buffer;
  self.postMessage({type:'progress',stage:'Initializing OpenCascade WebAssembly…'});
  if(!importerPromise){
   importerPromise=(async()=>{
    const response=await fetch(wasmUrl);
    if(!response.ok)throw new Error(`Unable to load the OpenCascade WebAssembly module (HTTP ${response.status}).`);
    const wasmBinary=await response.arrayBuffer();
    return await occtImportJs({wasmBinary});
   })();
  }
  importer=await importerPromise;
  self.postMessage({type:'progress',stage:'Converting STEP geometry…'});
  const result=importer.ReadStepFile(new Uint8Array(buffer),{
   linearUnit:'millimeter',
   linearDeflectionType:'bounding_box_ratio',
   linearDeflection:0.001,
   angularDeflection:0.5
  });
  if(!result.success){self.postMessage({success:false,error:'OpenCascade could not parse the STEP file. Check that the file is complete and valid.'});return;}
  self.postMessage({success:true,result});
 }catch(error){
  importerPromise=null;importer=null;
  self.postMessage({success:false,error:error instanceof Error?error.message:String(error)});
 }
};
