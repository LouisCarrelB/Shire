"""Noms, rangs et lignees de la taxonomie NCBI (nodes.dmp, names.dmp, merged.dmp).

Un MSA ColabFold donne une accession, donc un taxid NCBI, mais aucune lignee. La
taxonomie NCBI fournit ce qu'un en-tete omicsMSA porte deja.
"""
import os
import re

FILES = ("nodes.dmp", "names.dmp", "merged.dmp")
_ROOTS = {"1", "131567"}     # root, cellular organisms : ne disent rien de l'organisme


class NcbiTaxonomy:
    def __init__(self, folder):
        self._parent, self._rank, self._name, self._merged = {}, {}, {}, {}
        for fields in self._rows(folder, "nodes.dmp"):
            self._parent[fields[0]], self._rank[fields[0]] = fields[1], fields[2]
        for fields in self._rows(folder, "names.dmp"):
            if fields[3] == "scientific name":
                self._name[fields[0]] = fields[1]
        for fields in self._rows(folder, "merged.dmp"):
            self._merged[fields[0]] = fields[1]
        self._genera = {self._name[t].strip("[]").lower() for t, rank in self._rank.items()
                        if rank == "genus" and t in self._name}

    @staticmethod
    def _rows(folder, name):
        with open(os.path.join(folder, name), encoding="utf-8") as handle:
            for line in handle:
                yield line.rstrip("\t|\n").split("\t|\t")

    def _lineage(self, taxid):
        """Taxids du taxon a la racine, `cellular organisms` et `root` exclus."""
        taxid, out = str(taxid or "").strip(), []
        taxid = self._merged.get(taxid, taxid)
        while taxid in self._parent and taxid not in _ROOTS:
            out.append(taxid)
            taxid = self._parent[taxid]
        return out

    def names(self, taxid):
        """Lignee en noms, du taxon a la racine. Vide si le taxid est inconnu."""
        return [self._name.get(t, "") for t in self._lineage(taxid)]

    def is_genus_or_below(self, taxid, name=""):
        """True pour un genre et tout ce qu'il contient.

        NCBI laisse sans genre les especes dont le genre est conteste
        ([Torrubiella] hemipterigena) : `name` commence alors par ce genre.
        """
        ranks = {self._rank[t] for t in self._lineage(taxid)}
        if ranks & {"genus", "subgenus"}:
            return True
        first = re.split(r"[ _]", name.replace("[", "").replace("]", "").strip())[0]
        return "species" in ranks and first.lower() in self._genera
