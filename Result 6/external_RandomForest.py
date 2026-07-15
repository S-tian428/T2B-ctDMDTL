import numpy as np
import time
from tensorflow.keras.utils import to_categorical
from sklearn.metrics import roc_curve, auc, accuracy_score
import matplotlib.pyplot as plt
from joblib import load

np.random.seed(42)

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
    plt.plot(fpr, tpr, lw=2, label=f"ROC curve (AUC = {roc_auc:.2f})")
    plt.plot([0, 1], [0, 1], linestyle='--', lw=2, label="Random Chance")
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
    t = time.time()

    # === External validation set ===
    feature_file = "/data2/home/lixr/DeepDEP-master/Simulate_smoothmatrix/trans_ctDNA_smoothmatrix_featuregene.txt"
    label_file   = "/data2/home/lixr/DeepDEP-master/Simulate_smoothmatrix/ctDNA_label.txt"

    X_ext, y_ext_raw, sample_names_feat, gene_names = load_data(feature_file)

    sample_names_label = []
    labels_text = []
    with open(label_file, "r") as f:
        next(f)
        for line in f:
            values = line.rstrip("\n").split("\t")
            labels_text.append(values[0])
            sample_names_label.append(values[1])

    mapping = dict(zip(sample_names_label, labels_text))
    labels_ordered = [mapping[s] for s in sample_names_feat]

    label_mapping = {'HR': 0, 'TNBC': 1, 'HER2': 2}
    y_ext = np.array([label_mapping[l] for l in labels_ordered], dtype=int)
    X_ext = np.array(X_ext, dtype=np.float32)

    class_names = ['HR', 'TNBC', 'HER2']
    num_classes = len(class_names)
    y_ext_cat = to_categorical(y_ext, num_classes=num_classes)

    print("External validation dataset successfully loaded.")
    print("External X shape:", X_ext.shape, "y shape:", y_ext.shape)

    # === Load best RF-only model ===
    rf_model_path = "/data2/home/lixr/DeepDEP-master/results_20241220/RandomForest/best_rf_model.joblib"
    rf_model = load(rf_model_path)
    print("RF-only model loaded successfully from:", rf_model_path)

    # === Predict ===
    y_proba = rf_model.predict_proba(X_ext)
    y_pred = np.argmax(y_proba, axis=1)

    ext_acc = accuracy_score(y_ext, y_pred)
    print(f"External Accuracy: {ext_acc:.4f}")

    fpr, tpr, _ = roc_curve(y_ext_cat.ravel(), y_proba.ravel())
    micro_auc = auc(fpr, tpr)
    print(f"External Micro-average AUC: {micro_auc:.4f}")

    out_pdf = "/data2/home/lixr/DeepDEP-master/results_20241220/RandomForest/Random_Validation_ROC_Curve.pdf"
    plot_auc_curve(fpr, tpr, micro_auc, title="Random-Validation ROC Curve", save_path=out_pdf)

    print("Finished. Elapsed time (s):", round(time.time() - t, 2))
