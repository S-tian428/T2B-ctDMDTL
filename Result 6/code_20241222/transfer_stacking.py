print("Starting to run transfer_stacking.py with ctDNA...")

import pickle
import numpy as np
import time
from keras import models
import tensorflow as tf
from keras.layers import Dense, merge, Dropout, BatchNormalization
from keras.callbacks import EarlyStopping
from tensorflow.keras.utils import to_categorical
from keras.optimizers import Adam
from keras.models import load_model, Model
from keras.callbacks import ReduceLROnPlateau
from imblearn.over_sampling import ADASYN,RandomOverSampler
from xgboost import XGBClassifier
from lightgbm import LGBMClassifier
from sklearn.model_selection import StratifiedKFold, train_test_split
from sklearn.metrics import roc_auc_score, roc_curve, auc, accuracy_score
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier,StackingClassifier, VotingClassifier, AdaBoostClassifier
from sklearn.svm import SVC
import matplotlib.pyplot as plt
from joblib import dump, load
import shutil
from sklearn.linear_model import LogisticRegression
from sklearn.neural_network import MLPClassifier
from sklearn.neighbors import KNeighborsClassifier
from sklearn.tree import DecisionTreeClassifier
from multiprocessing import Pool
from xgboost import XGBClassifier
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier, ExtraTreesClassifier
from lightgbm import LGBMClassifier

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

# Print Class Distribution
def print_class_distribution(y, set_name, class_names):
    unique, counts = np.unique(y, return_counts=True)
    distribution = dict(zip([class_names[i] for i in unique], counts))
    print(f'{set_name} set size: {len(y)} samples')
    print(f'{set_name} class distribution: {distribution}')

def plot_auc(tprs,mean_fpr, micro_aucs, set_name):
    plt.figure(figsize=(8, 6))
    for fold, tpr in enumerate(tprs):
        plt.plot(mean_fpr, tpr, lw=1, alpha=0.8, label=f"Fold {fold + 1} (AUC = {micro_aucs[fold]:.2f})")
    mean_tpr = np.mean(tprs, axis=0)
    mean_tpr[-1] = 1.0
    mean_auc = auc(mean_fpr, mean_tpr)
    plt.plot(mean_fpr, mean_tpr, color='b', label=f"Mean ROC (AUC = {mean_auc:.2f})", lw=2, alpha=0.9)
    plt.plot([0, 1], [0, 1], linestyle='--', color='gray', lw=2, label="Random")
    plt.title(f"{set_name} Micro-average ROC Curve (10-Fold Cross-Validation)", fontsize=14)
    plt.xlabel("False Positive Rate", fontsize=12)
    plt.ylabel("True Positive Rate", fontsize=12)
    plt.legend(loc="lower right", fontsize=10)
    plt.grid(alpha=0.3)
    plt.tight_layout()

    plt.savefig(f'/student2/DeepDEP-master/results_20241220/stacking_model/self_learning/{set_name}_ROC_Curve.pdf', format='pdf')
    plt.show()

if __name__ == '__main__':
    # === Data Loading ===

    # Load ctDNA feature matrix and labels
    data_mut_ctDNA, data_labels_mut_ctDNA, sample_names_mut_ctDNA, gene_names_mut_ctDNA = load_data(
        "/student2/DeepDEP-master/data_20241220/trans_ctDNA_smoothmatrix_featuregene.txt")
    file_path = '/student2/DeepDEP-master/data_20241220/ctDNA_label.txt'
    sample_names = []
    with open(file_path, 'r') as f:
        next(f)
        for line in f:
            values = line.replace('\n', '').split('\t')
            sample_name = values[1]
            label = values[0]
            sample_names.append(sample_name)
            data_labels_mut_ctDNA.append(label)

    # Map sample names to labels and ensure consistent ordering
    mapping = dict(zip(sample_names, data_labels_mut_ctDNA))
    sort_data_labels_mut_ctDNA = [mapping[sample] for sample in sample_names_mut_ctDNA]

    # Convert labels to numerical values
    label_mapping = {'HR': 0, 'TNBC': 1, 'HER2': 2,}
    encoded_sort_data_labels_mut_ctDNA = [label_mapping[label] for label in sort_data_labels_mut_ctDNA]

    print("\nDatasets successfully loaded.")

    # === Model Loading ===

    # Load the Pre-trained Model
    premodel_mut = pickle.load(open('/student2/DeepDEP-master/results_20241220/autoencoders/ctDNA_autoencoder/self_learning/sam_premodel_tcga_mut_512_128_32_demo.pickle', 'rb'))

    # Model Parameters
    activation_func = 'relu'
    activation_func2 = 'softmax'
    init = 'he_uniform'
    batch_size = 128
    num_epoch = 500

    # ===Data Preprocessing ===
    data_mut_ctDNA = data_mut_ctDNA.tolist()
    combined_data = []
    for data, label in zip(data_mut_ctDNA, encoded_sort_data_labels_mut_ctDNA):
        combined_data.append(data + [label])

    X = [data[:-1] for data in combined_data]
    y = [data[-1] for data in combined_data]

    # Convert to numpy arrays
    data = np.array(X)
    labels = np.array(y)

    # Define class names and number of classes
    class_names = ['HR', 'TNBC', 'HER2']
    num_classes = len(class_names)

    # Use train_test_split with stratify parameter
    X_train_all, X_test, y_train_all, y_test = train_test_split(data, labels, test_size=0.1, random_state=42, stratify=labels)

    print_class_distribution(y_train_all, "Training", class_names)
    print_class_distribution(y_test, "Testing", class_names)

    # === Cross-validation Parameters ===
    n_splits = 10
    shuffle = True
    random_state = 0
    kf = StratifiedKFold(n_splits=n_splits, shuffle=shuffle, random_state=random_state)
    fold = 0

    # Lists to store TPR values and AUC scores for each fold
    valid_tprs = []
    valid_mean_fpr = np.linspace(0, 1, 100)
    valid_micro_aucs = []


    best_fold = -1
    best_valid_auc = 0
    best_valid_accuracy = 0
    best_model_mut_path = None
    best_stacked_model_path = None

    # === Model Training ===
    for fold, (train_index, val_index) in enumerate(kf.split(X_train_all, y_train_all)):
        print(f"Training fold {fold + 1}/{n_splits}...")

        # Split X_train_all into training and validation sets
        X_train = X_train_all[train_index]
        X_valid = X_train_all[val_index]
        y_train = y_train_all[train_index]
        y_valid = y_train_all[val_index]

        # Oversample the training set using ADASYN
        adasyn = ADASYN(random_state=0)
        X_resampled_train, y_resampled_train = adasyn.fit_resample(X_train, y_train)

        print_class_distribution(y_resampled_train, 'sampled Training', class_names)
        print_class_distribution(y_valid, 'Validation', class_names)

        # Convert datasets to numpy arrays
        X_train_np = np.array(X_train)
        X_valid_np = np.array(X_valid)

        y_train_np = np.array(y_train)
        y_valid_np = np.array(y_valid)

        # One-hot encode labels for categorical cross-entropy
        y_train_categorical = to_categorical(y_train, num_classes=num_classes)
        y_valid_categorical = to_categorical(y_valid, num_classes=num_classes)

        X_resampled_train_np = np.array(X_resampled_train)
        y_resampled_train_np = np.array(y_resampled_train)
        y_resampled_train_categorical = to_categorical(y_resampled_train, num_classes=num_classes)

        t = time.time()

        # === Model Initialization ===
        model_mut = models.Sequential()
        model_mut.add(Dense(output_dim=512, input_dim=premodel_mut[0][0].shape[0], activation=activation_func,
                            weights=premodel_mut[0], trainable=True))
        model_mut.add(Dense(output_dim=128, input_dim=512, activation=activation_func,weights=premodel_mut[1],
                            trainable=True))
        model_mut.add(Dense(output_dim=32, input_dim=128, activation=activation_func, weights=premodel_mut[2],
                            trainable=True))


        # Save the trained model for this fold
        model_mut_path = f"/student2/DeepDEP-master/results_20241220/stacking_model/self_learning/model_mut_fold_{fold+1}.h5"
        model_mut.save(model_mut_path)
        print(f"Model saved to {model_mut_path}")

        # === Feature Extraction ===
        feature_extractor = Model(inputs=model_mut.input, outputs=model_mut.layers[-1].output)

        train_features = feature_extractor.predict(X_train_np)
        valid_features = feature_extractor.predict(X_valid_np)

        print("Train features shape:", train_features.shape)
        print("Valid features shape:", valid_features.shape)

        # === Stacking Model Initialization ===

        # base_estimators = [
        #     ("XGBoost",
        #      XGBClassifier(n_estimators=100, learning_rate=0.1, max_depth=6, random_state=42, use_label_encoder=False,
        #                    eval_metric="logloss", n_jobs=-1)),
        #     ("RandomForest", RandomForestClassifier(n_estimators=100, max_depth=5, random_state=42, n_jobs=-1)),
        #     ("SVC", SVC(kernel='linear', probability=True, n_jobs=-1))
        # ]
        #
        # meta_model = LogisticRegression(solver='liblinear', random_state=42)
        #
        # stacked_model = StackingClassifier(
        #     estimators=base_estimators,
        #     final_estimator=meta_model,
        #     stack_method='predict_proba',
        # )

        base_estimators = [
            ("XGBoost",
             XGBClassifier(n_estimators=100, learning_rate=0.1, max_depth=6, random_state=42, use_label_encoder=False,
                           eval_metric="logloss", n_jobs=-1)),  # XGBoost 支持多线程
            ("RandomForest",
             RandomForestClassifier(n_estimators=100, max_depth=5, random_state=42, n_jobs=-1)),  # 随机森林支持多线程
            ("GradientBoosting",
             GradientBoostingClassifier(n_estimators=100, max_depth=5, random_state=42)),  # 梯度提升决策树（支持多线程部分操作）
            ("ExtraTrees",
             ExtraTreesClassifier(n_estimators=100, max_depth=5, random_state=42, n_jobs=-1)),  # 极端随机树支持多线程
            ("LightGBM",
             LGBMClassifier(n_estimators=100, num_leaves=31, random_state=42, n_jobs=-1))  # LightGBM 支持多线程
        ]
        meta_model = LogisticRegression(solver='liblinear', random_state=42)

        stacked_model = StackingClassifier(
            estimators=base_estimators,
            final_estimator=meta_model,
            stack_method='predict_proba',
            n_jobs=-1
        )

        # Train the stacking model on extracted features
        stacked_model.fit(train_features, y_train_np)

        # Save the stacking model for this fold
        stacked_model_path = f"/student2/DeepDEP-master/results_20241220/stacking_model/self_learning/stacked_model_fold_{fold + 1}.joblib"
        dump(stacked_model, stacked_model_path)
        print(f"Stacked model saved to {stacked_model_path}")

        # Evaluate on the validation set
        y_valid_proba = stacked_model.predict_proba(valid_features) if hasattr(stacked_model,
                                                                       "predict_proba") else stacked_model.decision_function(
            valid_features)
        if len(y_valid_proba.shape) == 1:
            y_valid_proba = np.vstack([1 - y_valid_proba, y_valid_proba]).T

        valid_predictions = np.argmax(y_valid_proba, axis=1)
        valid_accuracy = accuracy_score(y_valid_np, valid_predictions)
        print(f"Stacking Valid Accuracy: {valid_accuracy:.4f}")

        # Compute ROC curve and micro-average AUC for validation set
        valid_fpr, valid_tpr, _ = roc_curve(y_valid_categorical.ravel(), y_valid_proba.ravel())
        valid_roc_auc = auc(valid_fpr, valid_tpr)
        valid_micro_aucs.append(valid_roc_auc)

        valid_interp_tpr = np.interp(valid_mean_fpr, valid_fpr, valid_tpr)
        valid_interp_tpr[0] = 0.0
        valid_tprs.append(valid_interp_tpr)

        print(f"Fold {fold + 1} Validation-Micro-average AUC: {valid_roc_auc:.4f}")

        # Update the best model if the current fold's validation AUC is the highest
        if valid_roc_auc > best_valid_auc:
            best_valid_auc = valid_roc_auc
            best_fold = fold + 1
            best_model_mut_path = model_mut_path
            best_stacked_model_path = stacked_model_path


    plot_auc(valid_tprs, valid_mean_fpr, valid_micro_aucs, "Validation")

    print(f"Best fold: {best_fold}, Validation AUC: {best_valid_auc:.4f}")
    print(f"Best model_mut path: {best_model_mut_path}")
    print(f"Best stacked_model path: {best_stacked_model_path}")

    new_model_mut_path = f"/student2/DeepDEP-master/results_20241220/stacking_model/self_learning/best_model_mut.h5"
    new_stacked_model_path = f"/student2/DeepDEP-master/results_20241220/stacking_model/self_learning/best_stacked_model.joblib"
    shutil.copy(best_model_mut_path, new_model_mut_path)
    shutil.copy(best_stacked_model_path, new_stacked_model_path)

    # Evaluate on the test set
    model_mut = load_model(new_model_mut_path)
    stacked_model = load(new_stacked_model_path)

    X_test_np = np.array(X_test)
    y_test_np = np.array(y_test)
    y_test_categorical = to_categorical(y_test, num_classes=num_classes)

    feature_extractor = Model(inputs=model_mut.input, outputs=model_mut.layers[-1].output)
    test_features = feature_extractor.predict(X_test_np)

    y_test_proba = stacked_model.predict_proba(test_features) if hasattr(stacked_model,
                                                                         "predict_proba") else stacked_model.decision_function(
        test_features)
    if len(y_test_proba.shape) == 1:
        y_test_proba = np.vstack([1 - y_test_proba, y_test_proba]).T

    test_predictions = np.argmax(y_test_proba, axis=1)
    test_accuracy = accuracy_score(y_test_np, test_predictions)
    print(f"Stacking Test Accuracy: {test_accuracy:.4f}")

    test_fpr, test_tpr, _ = roc_curve(y_test_categorical.ravel(), y_test_proba.ravel())
    test_micro_auc = auc(test_fpr, test_tpr)
    print(f"Test-Micro-average AUC: {test_micro_auc:.4f}")

    plt.figure(figsize=(8, 6))
    plt.plot(test_fpr, test_tpr, color='b', lw=2, label=f"Micro-average ROC curve (AUC = {test_micro_auc:.2f})")
    plt.plot([0, 1], [0, 1], linestyle='--', color='gray', lw=2, label="Random Chance")
    plt.xlim([0.0, 1.0])
    plt.ylim([0.0, 1.05])
    plt.xlabel("False Positive Rate", fontsize=12)
    plt.ylabel("True Positive Rate", fontsize=12)
    plt.title("Stacking Model Test ROC Curve", fontsize=14)
    plt.legend(loc="lower right", fontsize=10)
    plt.grid(alpha=0.3)
    plt.tight_layout()

    plt.savefig(f'/student2/DeepDEP-master/results_20241220/stacking_model/self_learning/Testing_ROC_Curve.pdf', format='pdf')
    plt.show()
