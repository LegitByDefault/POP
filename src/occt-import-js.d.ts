declare module '@sunbox/occt-import-js' {
  type OcctMeshArray = { array: number[] | number[][] };
  type OcctMesh = {
    name?: string;
    color?: number[];
    attributes: { position: OcctMeshArray; normal?: OcctMeshArray };
    index: OcctMeshArray;
  };
  type OcctNode = { name?: string; meshes?: number[]; children?: OcctNode[] };
  type OcctResult = { success: boolean; root?: OcctNode; meshes?: OcctMesh[] };
  type OcctModule = { ReadStepFile(content: Uint8Array, params: Record<string, unknown> | null): OcctResult };
  const factory: (options?: { wasmBinary?: ArrayBuffer | Uint8Array }) => Promise<OcctModule>;
  export default factory;
}
declare module '@sunbox/occt-import-js/dist/occt-import-js.wasm?url' {
  const url: string;
  export default url;
}
