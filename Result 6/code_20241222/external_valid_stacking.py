import numpy as np
import time
import tensorflow as tf
from tensorflow.keras.utils import to_categorical
from keras.models import load_model, Model
from sklearn.metrics import roc_auc_score, roc_curve, auc, accuracy_score
import matplotlib.pyplot as plt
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

def plot_auc_curve(fpr, tpr, roc_auc, title="ROC Curve", save_path=None):

    plt.figure(figsize=(8, 6))
    plt.plot(fpr, tpr, color='b', lw=2, label=f"ROC curve (AUC = {roc_auc:.2f})")
    plt.plot([0, 1], [0, 1], linestyle='--', color='gray', lw=2, label="Random Chance")
    plt.xlim([0.0, 1.0])
    plt.ylim([0.0, 1.05])
    plt.xlabel("False Positive Rate", fontsize=12)
    plt.ylabel("True Positive Rate", fontsize=12)
    plt.title(title, fontsize=14)
    plt.legend(loc="lower right", fontsize=10)
    plt.grid(alpha=0.3)
    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, format='pdf')
        print(f"ROC curve saved to {save_path}")

    plt.show()


if __name__ == '__main__':
    # === Load New Samples ===
    data_mut_ctDNA, data_labels_mut_ctDNA, sample_names_mut_ctDNA, gene_names_mut_ctDNA = load_data(
        "/student2/DeepDEP-master/模拟验证集/trans_ctDNA_smoothmatrix_featuregene.txt")
    file_path = '/student2/DeepDEP-master/模拟验证集/ctDNA_label.txt'
    sample_names = []
    with open(file_path, 'r') as f:
        next(f)
        for line in f:
            values = line.replace('\n', '').split('\t')
            sample_name = values[1]
            label = values[0]
            sample_names.append(sample_name)
            data_labels_mut_ctDNA.append(label)

    mapping = dict(zip(sample_names, data_labels_mut_ctDNA))
    sort_data_labels_mut_ctDNA = [mapping[sample] for sample in sample_names_mut_ctDNA]

    label_mapping = {'HR': 0, 'TNBC': 1, 'HER2': 2,}
    encoded_sort_data_labels_mut_ctDNA = [label_mapping[label] for label in sort_data_labels_mut_ctDNA]

    print("Datasets successfully loaded.")

    # ===Data Preprocessing ===

    data_mut_ctDNA = data_mut_ctDNA.tolist()
    combined_data = []
    for data, label in zip(data_mut_ctDNA, encoded_sort_data_labels_mut_ctDNA):
        combined_data.append(data + [label])

    X = [data[:-1] for data in combined_data]
    y = [data[-1] for data in combined_data]

    class_names = ['HR', 'TNBC', 'HER2']
    num_classes = len(class_names)

    data = np.array(X)
    labels = np.array(y)
    y_categorical = to_categorical(labels, num_classes=num_classes)

    t = time.time()

    # Load the Mut-model
    model_path = "/student2/DeepDEP-master/results_20241220/stacking_model/self_learning/best_model_mut.h5"
    model_mut = load_model(model_path)
    print("Mut-model loaded successfully from:", model_path)
    model_mut.summary()

    feature_extractor = Model(inputs=model_mut.input, outputs=model_mut.layers[-1].output)

    data_features = feature_extractor.predict(data)

    # Load the stacked model
    stacked_model_path = "/student2/DeepDEP-master/results_20241220/stacking_model/self_learning/best_stacked_model.joblib"
    stacked_model = load(stacked_model_path)
    print("xgboost model loaded successfully from:", stacked_model_path)

    # Predict the New samples
    y_proba = stacked_model.predict_proba(data_features) if hasattr(stacked_model,
                                                                         "predict_proba") else stacked_model.decision_function(
        data_features)
    if len(y_proba.shape) == 1:
        y_proba = np.vstack([1 - y_proba, y_proba]).T

    data_predictions = np.argmax(y_proba, axis=1)
    data_accuracy = accuracy_score(labels, data_predictions)

    # Calculate ROC-AUC

    fpr, tpr, _ = roc_curve(y_categorical.ravel(), y_proba.ravel())
    micro_auc = auc(fpr, tpr)
    print(f"Simulate-Validation Micro-average AUC: {micro_auc:.4f}")

    plot_auc_curve(fpr, tpr, micro_auc, title="Simulate-Validation ROC Curve", save_path="/student2/DeepDEP-master/results_20241220/stacking_model/self_learning/Simulate-Validation ROC Curve.pdf")