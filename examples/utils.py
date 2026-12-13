"""
utils

Created by: Martin Sicho
On: 22.05.23, 10:12
"""
import logging
import os

from qsprpred.data import QSPRTable, MoleculeTable
from qsprpred.data.sources.papyrus import Papyrus
from qsprpred.data import ScaffoldSplit
from qsprpred.data.descriptors.fingerprints import MorganFP
from qsprpred.data.processing.feature_filters import LowVarianceFilter, HighCorrelationFilter
from qsprpred.data import DatasetPipeline
from qsprpred.models import Assessor
from qsprpred.data.chem.scaffolds import BemisMurcko
from qsprpred.models.scikit_learn import SklearnModel
from sklearn.model_selection import KFold


def fetch_example_dataset():
    """
    Use Papyrus to fetch the example set of ligands for the P51681 target.

    Returns:
        MoleculeTable: the example data set
    """
    # try to load from file
    name = "P51681_LIGANDS_nostereo"
    try:
        return MoleculeTable.fromFile(f"./data/{name}/{name}_meta.json")
    except FileNotFoundError:
        logging.warning("Data set not found. Fetching from Papyrus.")
    # otherwise fetch from Papyrus
    acc_keys = ["P51681"]
    quality = "high"
    papyrus = Papyrus(
        data_dir="./data",
        version="2024.09",
        stereo=False,
        descriptors=None,
        plus_only=True
    )
    return papyrus.getData(
        name,
        acc_keys,
        quality,
        use_existing=True  # use existing data set if it was already compiled before
    )


def prepare_example_dataset(mol_table, target_props, force_build=False):
    """
    Converts a molecule table to a QSPRDataset and prepares it for training.

    Args:
        mol_table: molecule table to convert
        target_props: target properties to use as specified in the QSPRPred package
        force_build: if True, the dataset will be prepared even if it already exists

    Returns:
        QSPRDataset: the prepared data set
        DatasetPipeline: the dataset preparation pipeline

    """

    dataset = QSPRTable.fromMolTable(mol_table, target_props=target_props)
    if not force_build and not dataset.hasDescriptors():
        dataset.addDescriptors([MorganFP(radius=3, nBits=2048)])
    else:
        print("Descriptors already prepared. Preparation skipped.")
    split = ScaffoldSplit(
        scaffold=BemisMurcko(),
        test_fraction=0.2
    )
    lv = LowVarianceFilter(0.05)
    hc = HighCorrelationFilter(0.8)
    pipeline = DatasetPipeline(
        steps={"lv": lv, "hc": hc},
    )
    dataset.addSplit(split, "scaffoldsplit")
    dataset.save()
    print(f"Number of samples train set: {len(dataset)}")
    _, test_ids = dataset.getSplit("scaffoldsplit", "ids")[0]
    print(
        f"Number of samples test set: {len(test_ids)}, {len(test_ids) / len(dataset) * 100}%")

    return dataset, pipeline


def fetch_example_models(models, target_props, force_build=False):
    """
    Use the example data set to build example models if they do not exist. Reload old models otherwise.

    Args:
        models: classes of scikit-learn models to use
        target_props: target properties to use as specified in the QSPRPred package
        force_build: if True, the models will be built even if they already exist

    Returns:
        list of fitted and evaluated models
    """

    dataset = fetch_example_dataset()

    # train the models
    fitted_models = []
    used_datasets = []
    for model, prop in zip(models, target_props):
        ds, pipeline = prepare_example_dataset(dataset, prop, force_build=force_build)
        model = SklearnModel(
            base_dir='data',
            alg=model,
            name=model.__name__
        )

        # only train if required
        if force_build or not os.path.exists(model.metaFile):
            metric = "roc_auc" if ds.targetProperties[0].task.isClassification() else "r2"
            
            train_ids, test_ids = ds.getSplit("scaffoldsplit", "ids")[0]
            crossval = Assessor(
                name="cross-validation",
                scoring = metric,
                split=KFold(n_splits=5, shuffle=True, random_state=42),
            )
            print(crossval(model, ds[train_ids], pipeline))

            # and on the test set
            testval = Assessor(name="test-set", scoring = metric, split="scaffoldsplit")
            print(testval(model, ds, pipeline))
            
            model.fitDataset(ds, pipeline)

        fitted_models.append(model)
        used_datasets.append(ds)

    return fitted_models, used_datasets
