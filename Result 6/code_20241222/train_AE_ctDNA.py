print("Starting to run train_AE_ctDNA.py with gene mutation data of tissue...")

import pickle
from keras import models
from keras.layers import Dense, BatchNormalization
import numpy as np
import time
from imblearn.over_sampling import ADASYN, RandomOverSampler
from tensorflow.keras.callbacks import EarlyStopping
from keras.optimizers import Adam
from sklearn.model_selection import train_test_split


def print_class_distribution(y, set_name, class_names):
    unique, counts = np.unique(y, return_counts=True)
    distribution = dict(zip([class_names[i] for i in unique], counts))
    print(f'{set_name} set size: {len(y)} samples')
    print(f'{set_name} class distribution: {distribution}')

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

def AE_dense_3layers(input_dim, first_layer_dim, second_layer_dim, third_layer_dim,activation_func, init='he_uniform'):
    print('input_dim = ', input_dim)
    print('first_layer_dim = ', first_layer_dim)
    print('second_layer_dim = ', second_layer_dim)
    print('third_layer_dim = ', third_layer_dim)

    print('init = ', init)
    model = models.Sequential()
    model.add(Dense(output_dim=first_layer_dim, input_dim=input_dim, activation=activation_func, init = init))
    model.add(Dense(output_dim = second_layer_dim, input_dim = first_layer_dim, activation=activation_func, init=init))
    model.add(Dense(output_dim = third_layer_dim, input_dim = second_layer_dim, activation=activation_func, init=init))
    model.add(Dense(output_dim = second_layer_dim, input_dim = third_layer_dim, activation=activation_func, init=init))
    model.add(Dense(output_dim = first_layer_dim, input_dim = second_layer_dim, activation=activation_func, init=init))
    model.add(Dense(output_dim = input_dim, input_dim = first_layer_dim, activation=activation_func, init=init))

    return model

def save_weight_to_pickle(model, file_name):
    print('saving weights')
    weight_list = []
    for layer in model.layers:
        weight_list.append(layer.get_weights())
    with open(file_name, 'wb') as handle:
        pickle.dump(weight_list, handle)


def load_weights_from_pickle(model, file_name):
    with open(file_name, 'rb') as handle:
        weight_list = pickle.load(handle)

    for i, layer in enumerate(model.layers):
        if len(weight_list) > i:
            layer.set_weights(weight_list[i])


if __name__ == '__main__':
    # load tissue mutation data
    data_mut, data_labels_mut, sample_names_mut, gene_names_mut = load_data("/student2/DeepDEP-master/data_20241220/trans_ctDNA_smoothmatrix_featuregene.txt")
    file_path = '/student2/DeepDEP-master/data_20241220/ctDNA_label.txt'
    sample_names = []
    with open(file_path, 'r') as f:
        next(f)
        for line in f:
            values = line.replace('\n', '').split('\t')
            sample_name = values[1]
            label = values[0]
            sample_names.append(sample_name)
            data_labels_mut.append(label)

    # Map sample names to labels and ensure consistent ordering
    mapping = dict(zip(sample_names, data_labels_mut))
    sort_data_labels_mut = [mapping[sample] for sample in sample_names_mut]

    # Convert labels to numerical values
    label_mapping = {'HR': 0, 'TNBC': 1, 'HER2': 2}
    encoded_sort_data_labels_mut = [label_mapping[label] for label in sort_data_labels_mut]

    print("\nDatasets successfully loaded.")

    class_names = ['HR', 'TNBC', 'HER2']
    num_classes = len(class_names)

    print_class_distribution(encoded_sort_data_labels_mut, "tissue", class_names)

    adasyn = ADASYN(random_state=0)

    # Use train_test_split with stratify parameter
    X_train_all, X_test, y_train_all, y_test = train_test_split(data_mut, encoded_sort_data_labels_mut, test_size=0.1, random_state=42,
                                                                stratify=encoded_sort_data_labels_mut)

    X_resampled, y_resampled = adasyn.fit_resample(X_train_all, y_train_all)

    print_class_distribution(y_resampled, "sampled_tissue", class_names)

    input_dim = data_mut.shape[1]
    print(f"Input Dimension:{input_dim}")

    # Model Parameters
    first_layer_dim = 512
    second_layer_dim = 128
    third_layer_dim = 32

    batch_size = 128
    epoch_size = 500
    activation_function = 'relu'
    init = 'he_uniform'
    model_save_name = "sam_premodel_tcga_mut_%d_%d_%d" % (first_layer_dim, second_layer_dim, third_layer_dim)

    early_stopping = EarlyStopping(
        monitor='loss',
        patience=20,
        verbose=1,
        restore_best_weights=True
    )

    t = time.time()

    # Model Initialization
    model = AE_dense_3layers(input_dim = input_dim, first_layer_dim = first_layer_dim, second_layer_dim = second_layer_dim, third_layer_dim = third_layer_dim, activation_func=activation_function, init=init)

    # Transfer learning:Load Tissue Autoencoder to Fine Tune
    load_weights_from_pickle(model, '/student2/DeepDEP-master/results_20241220/autoencoders/tissue_autoencoder/sam_premodel_tcga_mut_512_128_32_demo.pickle')
    model.compile(loss = 'categorical_crossentropy', optimizer = Adam(lr=0.01))

    # Train the model

    history = model.fit(X_resampled, X_resampled, nb_epoch=epoch_size, batch_size=batch_size, shuffle=True, callbacks=[early_stopping])
    cost = model.evaluate(X_resampled, X_resampled, verbose=1)

    print('\n\nAutoencoder training completed in %.1f mins.\n with testloss:%.4f' % ((time.time() - t) / 60, cost))
    save_weight_to_pickle(model, '/student2/DeepDEP-master/results_20241220/autoencoders/ctDNA_autoencoder/fine_tuning/' + model_save_name + '_demo.pickle')
    print("\nResults saved in /student2/DeepDEP-master/results_20241220/autoencoders/ctDNA_autoencoder/fine_tuning/%s_demo.pickle\n\n" % model_save_name)




