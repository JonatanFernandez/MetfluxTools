// Re-export only the two statistics helpers the prototype needs from the real module, so the
// prototype uses the project's own exact Student-t and Benjamini-Hochberg, not a reimplementation.
export { studentTP, fdr, parseWideTable, splitByPattern, contrast } from "../../js/core/metcontrast.js";
