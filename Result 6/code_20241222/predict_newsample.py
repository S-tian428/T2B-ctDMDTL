import numpy as np
import tensorflow as tf
from keras.models import load_model, Model
from joblib import dump, load

np.random.seed(42)
tf.random.set_random_seed(42)

def load_data(filename):
    data = []
    gene_names = []
    data_labels = []
    lines = open(filename).readlines()
    sample_names = lines[0].replace('\n', '').split('\t')[1:]
    dx = 1

    for line in lines[dx:]:
        values = line.replace('\n', '').split('\t')
        gene = str.upper(values[0])
        gene_names.append(gene)
        data.append(values[1:])
    data = np.array(data, dtype='float32')
    data = np.transpose(data)
    return data, data_labels, sample_names, gene_names

if __name__ == '__main__':
    # === Load New Samples ===
    data_mut_ctDNA, data_labels_mut_ctDNA, sample_names_mut_ctDNA, gene_names_mut_ctDNA = load_data(
        "/student2/DeepDEP-master/外部验证集/trans_ctDNA_smoothmatrix_featuregene.txt")

    print("Datasets successfully loaded.")

    data_mut_ctDNA = data_mut_ctDNA.tolist()

    data = np.array(data_mut_ctDNA)

    # Load the Mut-model
    model_path = "/student2/DeepDEP-master/results_20241220/no_pretrain/model_mut_best.h5"
    model_mut = load_model(model_path)
    print("Mut-model loaded successfully from:", model_path)
    model_mut.summary()

    feature_extractor = Model(inputs=model_mut.input, outputs=model_mut.layers[-2].output)

    data_features = feature_extractor.predict(data)

    # Load the stacking model
    stacked_model_path = "/student2/DeepDEP-master/results_20241220/no_pretrain/stacked_model.joblib"
    stacked_model = load(stacked_model_path)
    print("Stacked model loaded successfully from:", stacked_model_path)

    # Predict the New samples
    y_proba = stacked_model.predict_proba(data_features) if hasattr(stacked_model,
                                                                         "predict_proba") else stacked_model.decision_function(
        data_features)
    if len(y_proba.shape) == 1:
        y_proba = np.vstack([1 - y_proba, y_proba]).T

    data_predictions = np.argmax(y_proba, axis=1)