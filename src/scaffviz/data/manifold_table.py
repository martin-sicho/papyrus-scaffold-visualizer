"""
manifold_table

Created by: Martin Sicho
On: 17.01.23, 17:20
"""
import numpy as np
from qsprpred.data import MoleculeTable
from scaffviz.clustering.manifold import Manifold


class ManifoldTable(MoleculeTable):

    @staticmethod
    def fromMolTable(mol_table : MoleculeTable, name=None):
        name = name if name is not None else mol_table.name
        mol_table.getDescriptors
        mt = ManifoldTable(mol_table.storage, name, path=mol_table.rootDir)
        mt.descriptors = mol_table.descriptors
        return mt

    def getManifoldData(self, manifold: Manifold):
        if any([prop.startswith(str(manifold)) for prop in self.getProperties()]):
            manifold_props = [prop for prop in self.getProperties() if prop.startswith(str(manifold))]
            return self.getSubset(manifold_props)
        else:
            return None
    

    def addManifoldData(self, manifold : Manifold, recalculate=True):
        manifold_data = self.getManifoldData(manifold)
        manifold_cols = []
        if manifold_data is not None:
            manifold_cols = manifold_data.getProperties()
            manifold_cols = [col for col in manifold_cols if col.startswith(str(manifold))]
        if recalculate or manifold_data is None:
            if not self.hasDescriptors():
                raise ValueError("Descriptors must be calculated before adding manifold data.")
            X = manifold.fit_transform(self.getDescriptors())
            manifold_cols = []
            x = np.transpose(X)
            for i, dim in enumerate(x):
                col_name = f"{manifold}_{i + 1}"
                manifold_cols.append(col_name)
                self.addProperty(col_name, dim)

        return manifold_cols
