# -*- coding: utf-8 -*-
from qtools.encoding import onehot_encoding
from tensorflow.keras import Sequential
from tensorflow.keras.layers import Input,Conv1D, AveragePooling1D, Flatten, Dense, Dropout, Softmax
from qtools.regularizers import WeightEntropyRegularizer
import numpy as np
   

def fully_connected_model(vector_length,mean_vector, reg_strength, reg_temperatur, output_dims):
    entropy_reg=WeightEntropyRegularizer(mean_vector, strength=reg_strength, temperature=reg_temperatur)
    model = Sequential([
        Input(vector_length),
        Dense(output_dims, kernel_regularizer=entropy_reg)
        ])
    return model, entropy_reg

class fully_connected:
    def __init__(self, vector_length, mean_vector, reg_strength, reg_temperatur, output_dims=5):
        self.model, self.entropy_reg = fully_connected_model(vector_length, mean_vector,reg_strength,reg_temperatur, output_dims=output_dims)
        self.vector_length = vector_length
        self.input_dims =(vector_length,)
        self.output_dims = output_dims
        self.mean_vector = mean_vector




