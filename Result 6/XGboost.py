print("Starting to run xgboost_only_no_adasyn_training.py with ctDNA...")

import numpy as np
import matplotlib.pyplot as plt
import shutil
import os

from imblearn.over_sampling import ADASYN
from xgboost import XGBClassifier
from sklearn.model_selection import StratifiedKFold, train_test_split
from sklearn.metrics import accuracy_score, roc_curve, auc
from tensorflow.keras.utils import to_categorical
from joblib import dump, load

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

def print_class_distribution(y, set_name, class_names):
    unique, counts = np.unique(y, return_counts=True)
    distribution = dict(zip([class_names[i] for i in unique], counts))
    print(f'{set_name} set size: {len(y)} samples')
    print(f'{set_name} class distribution: {distribution}')

def plot_auc(tprs, mean_fpr, micro_aucs, set_name, out_pdf):
    plt.figure(figsize=(8, 6))
    for fold, tpr in enumerate(tprs):
        plt.plot(mean_fpr, tpr, lw=1, alpha=0.8, label=f"Fold {fold + 1} (AUC = {micro_aucs[fold]:.2f})")
    mean_tpr = np.mean(tprs, axis=0)
    mean_tpr[-1] = 1.0
    mean_auc = auc(mean_fpr, mean_tpr)
    plt.plot(mean_fpr, mean_tpr, label=f"Mean ROC (AUC = {mean_auc:.2f})", lw=2, alpha=0.9)
    plt.plot([0, 1], [0, 1], linestyle='--', lw=2, label="Random")
    plt.title(f"{set_name} Micro-average ROC Curve (10-Fold Cross-Validation)", fontsize=14)
    plt.xlabel("False Positive Rate", fontsize=12)
    plt.ylabel("True Positive Rate", fontsize=12)
    plt.legend(loc="lower right", fontsize=10)
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(out_pdf, format='pdf')
    plt.show()

if __name__ == '__main__':
    # === Data Loading ===
    X_all, y_all_raw, sample_names_feat, gene_names = load_data(
        "/data2/home/lixr/DeepDEP-master/20251218/trans_ctDNA_smoothmatrix_featuregene.txt"
    )

    label_file = "/data2/home/lixr/DeepDEP-master/20251218/ctDNA_label.txt"
    sample_names_label = []
    labels_text = []
    with open(label_file, "r") as f:
        next(f)
        for line in f:
            values = line.rstrip("\n").split("\t")
            labels_text.append(values[0])
            sample_names_label.append(values[1])

    # Align labels to feature-matrix sample order
    mapping = dict(zip(sample_names_label, labels_text))
    labels_ordered = [mapping[s] for s in sample_names_feat]

    # Encode labels
    label_mapping = {'HR': 0, 'TNBC': 1, 'HER2': 2}
    y_all = np.array([label_mapping[l] for l in labels_ordered], dtype=int)
    X_all = np.array(X_all, dtype=np.float32)

    class_names = ['HR', 'TNBC', 'HER2']
    num_classes = len(class_names)

    print("\nDatasets successfully loaded.")

    # === Train/Test split (same as your transfer script) ===
    X_train_all, X_test, y_train_all, y_test = train_test_split(
        X_all, y_all, test_size=0.1, random_state=42, stratify=y_all
    )
    print_class_distribution(y_train_all, "Training", class_names)
    print_class_distribution(y_test, "Testing", class_names)

    # === Cross-validation ===
    n_splits = 10
    kf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=0)

    valid_tprs = []
    valid_mean_fpr = np.linspace(0, 1, 100)
    valid_micro_aucs = []

    best_fold = -1
    best_valid_auc = 0.0
    best_xgboost_model_path = None

    out_dir = "/data2/home/lixr/DeepDEP-master/results_20241220/XGboost/"
    os.makedirs(out_dir, exist_ok=True)

    for fold, (train_index, val_index) in enumerate(kf.split(X_train_all, y_train_all)):
        print(f"\nTraining fold {fold + 1}/{n_splits}...")

        X_train = X_train_all[train_index]
        X_valid = X_train_all[val_index]
        y_train = y_train_all[train_index]
        y_valid = y_train_all[val_index]

        # === Keep ADASYN for reporting only (DO NOT use for training), to match transfer script ===
        adasyn = ADASYN(random_state=0)
        X_resampled_train, y_resampled_train = adasyn.fit_resample(X_train, y_train)
        print_class_distribution(y_resampled_train, "sampled Training", class_names)
        print_class_distribution(y_valid, "Validation", class_names)

        # === XGBoost trains on ORIGINAL (non-resampled) data, same spirit as transfer script ===
        xgb = XGBClassifier(
            n_estimators=50,               # match your transfer script
            random_state=42,
            use_label_encoder=False,
            eval_metric="logloss"
        )
        xgb.fit(X_train, y_train)

        # Save fold model
        fold_model_path = f"{out_dir}/xgboost_model_fold_{fold + 1}.joblib"
        dump(xgb, fold_model_path)
        print(f"XGBoost model saved to {fold_model_path}")

        # Validation evaluation
        y_valid_proba = xgb.predict_proba(X_valid)
        y_valid_cat = to_categorical(y_valid, num_classes=num_classes)

        valid_pred = np.argmax(y_valid_proba, axis=1)
        valid_acc = accuracy_score(y_valid, valid_pred)
        print(f"XGBoost Valid Accuracy: {valid_acc:.4f}")

        valid_fpr, valid_tpr, _ = roc_curve(y_valid_cat.ravel(), y_valid_proba.ravel())
        valid_auc = auc(valid_fpr, valid_tpr)
        valid_micro_aucs.append(valid_auc)

        interp_tpr = np.interp(valid_mean_fpr, valid_fpr, valid_tpr)
        interp_tpr[0] = 0.0
        valid_tprs.append(interp_tpr)

        print(f"Fold {fold + 1} Validation-Micro-average AUC: {valid_auc:.4f}")

        if valid_auc > best_valid_auc:
            best_valid_auc = valid_auc
            best_fold = fold + 1
            best_xgboost_model_path = fold_model_path

    # Plot CV ROC
    plot_auc(
        valid_tprs, valid_mean_fpr, valid_micro_aucs,
        set_name="Validation",
        out_pdf=f"{out_dir}/Validation_ROC_Curve.pdf"
    )

    print(f"\nBest fold: {best_fold}, Validation AUC: {best_valid_auc:.4f}")
    print(f"Best xgboost_model path: {best_xgboost_model_path}")

    # Copy best model
    best_model_final = f"{out_dir}/best_xgboost_model.joblib"
    shutil.copy(best_xgboost_model_path, best_model_final)

    # === Test evaluation ===
    xgb_best = load(best_model_final)

    y_test_cat = to_categorical(y_test, num_classes=num_classes)
    y_test_proba = xgb_best.predict_proba(X_test)

    test_pred = np.argmax(y_test_proba, axis=1)
    test_acc = accuracy_score(y_test, test_pred)
    print(f"XGBoost Test Accuracy: {test_acc:.4f}")

    test_fpr, test_tpr, _ = roc_curve(y_test_cat.ravel(), y_test_proba.ravel())
    test_micro_auc = auc(test_fpr, test_tpr)
    print(f"Test-Micro-average AUC: {test_micro_auc:.4f}")

    plt.figure(figsize=(8, 6))
    plt.plot(test_fpr, test_tpr, lw=2, label=f"Micro-average ROC curve (AUC = {test_micro_auc:.2f})")
    plt.plot([0, 1], [0, 1], linestyle='--', lw=2, label="Random Chance")
    plt.xlabel("False Positive Rate", fontsize=12)
    plt.ylabel("True Positive Rate", fontsize=12)
    plt.title("XGBoost Model Test ROC Curve", fontsize=14)
    plt.legend(loc="lower right", fontsize=10)
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(f"{out_dir}/Test_ROC_Curve.pdf", format='pdf')
    plt.show()
