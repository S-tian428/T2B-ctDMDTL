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

    # === Load External Validation Samples (feature matrix + labels) ===
    feature_file = "/data2/home/lixr/DeepDEP-master/Simulate_smoothmatrix/trans_ctDNA_smoothmatrix_featuregene.txt"
    label_file   = "/data2/home/lixr/DeepDEP-master/Simulate_smoothmatrix/ctDNA_label.txt"

    data_mut_ctDNA, data_labels_mut_ctDNA, sample_names_mut_ctDNA, gene_names_mut_ctDNA = load_data(feature_file)

    sample_names = []
    with open(label_file, 'r') as f:
        next(f)
        for line in f:
            values = line.rstrip('\n').split('\t')
            label = values[0]
            sample_name = values[1]
            sample_names.append(sample_name)
            data_labels_mut_ctDNA.append(label)

    # Align labels to feature matrix sample order
    mapping = dict(zip(sample_names, data_labels_mut_ctDNA))
    sort_labels = [mapping[sample] for sample in sample_names_mut_ctDNA]

    # Encode labels
    label_mapping = {'HR': 0, 'TNBC': 1, 'HER2': 2}
    y = np.array([label_mapping[l] for l in sort_labels], dtype=int)
    X = np.array(data_mut_ctDNA, dtype=np.float32)

    class_names = ['HR', 'TNBC', 'HER2']
    num_classes = len(class_names)
    y_categorical = to_categorical(y, num_classes=num_classes)

    print("External validation dataset successfully loaded.")
    print("External X shape:", X.shape, "y shape:", y.shape)

    # === Load XGBoost-only trained model ===
    # 注意：这里的路径应指向你“单独XGBoost训练脚本”输出的 best_xgboost_model.joblib
    xgboost_model_path = "/data2/home/lixr/DeepDEP-master/results_20241220/XGboost/best_xgboost_model.joblib"
    xgboost_model = load(xgboost_model_path)
    print("XGBoost-only model loaded successfully from:", xgboost_model_path)

    # === Predict on External Validation Set ===
    y_proba = xgboost_model.predict_proba(X) if hasattr(xgboost_model, "predict_proba") \
             else xgboost_model.decision_function(X)

    if len(y_proba.shape) == 1:
        y_proba = np.vstack([1 - y_proba, y_proba]).T

    y_pred = np.argmax(y_proba, axis=1)
    ext_acc = accuracy_score(y, y_pred)
    print(f"External Accuracy: {ext_acc:.4f}")

    # === Micro-average ROC/AUC (same as your existing script) ===
    fpr, tpr, _ = roc_curve(y_categorical.ravel(), y_proba.ravel())
    micro_auc = auc(fpr, tpr)
    print(f"External Micro-average AUC: {micro_auc:.4f}")

    # === Plot & Save ROC ===
    out_pdf = "/data2/home/lixr/DeepDEP-master/results_20241220/XGboost/Simulate_Validation_ROC_Curve.pdf"
    plot_auc_curve(fpr, tpr, micro_auc, title="XGBoost-only Simulate-Validation ROC Curve", save_path=out_pdf)

    print("Finished. Elapsed time (s):", round(time.time() - t, 2))
