import tensorflow as tf
from tensorflow.keras import regularizers


# class EntropyMonitor(tf.keras.callbacks.Callback):
#     def __init__(self, reg, dense_layer):
#         super().__init__()
#         self.reg, self.layer = reg, dense_layer

#     def on_epoch_end(self, epoch, logs=None):
#         k = self.layer.kernel
#         p = tf.nn.softmax(k * self.reg.mean_vector[:, None] / self.reg.temperature, axis=0)
#         H = -tf.reduce_sum(p * tf.math.log(p + self.reg.epsilon), axis=0)
#         h = H / tf.math.log(float(k.shape[0]))
#         logs["h_var"] = float(tf.math.reduce_variance(h))
#         logs["h_mean"] = float(tf.reduce_mean(h))
#         print(f"h per neuron: {h.numpy().round(3)}  var={logs['h_var']:.2e}")



def make_reg_metrics(layer, reg):
    def _h():
        k = layer.kernel
        p = tf.nn.softmax(k * reg.mean_vector[:, None] / reg.temperature, axis=0)
        H = -tf.reduce_sum(p * tf.math.log(p + reg.epsilon), axis=0)
        return H / tf.math.log(float(k.shape[0]))      # normalized entropy per neuron

    def regloss(y_true, y_pred):
        return tf.add_n(layer.losses)                   # strength * penalty

    def h_var(y_true, y_pred):
        epsilon=1e-9
        return reg.strength*tf.sqrt(epsilon+tf.math.reduce_variance(_h()))

    def h_mean(y_true, y_pred):
        return reg.strength*tf.reduce_mean(_h())

    return [regloss, h_var, h_mean]

class WeightEntropyRegularizer(regularizers.Regularizer):
    def __init__(self, mean_vector, strength=0, epsilon=1e-9, temperature=1):
        """
        mean_vector: 1D array/tensor, shape (input_dim,)
                     mean of each input position across all training vectors
        strength: float how strong this is applied to loss function
        """
        self.mean_vector = tf.constant(mean_vector, dtype=tf.float32)
        self.strength = tf.Variable(strength, trainable=False, dtype=tf.float32) # equivalent to lambda
        self.epsilon = epsilon # to avoid log(0)
        self.temperature = temperature

    def __call__(self, kernel):
        # kernel shape: (input_dim, num_outputs) -> e.g. (1891, 5)
        # normalize each output neuron's weight column by the mean input vector
        normalized = kernel * (self.mean_vector[:, None])

        # softmax over input positions (axis=0) -> distribution per output neuron
        probs = tf.nn.softmax(normalized/self.temperature, axis=0)

        # Shannon entropy per output neuron (per column)
        entropy_per_output = -tf.reduce_sum(probs * tf.math.log(probs + self.epsilon), axis=0)
        h = entropy_per_output / tf.math.log(tf.cast(tf.shape(kernel)[0], tf.float32))
        
        var = tf.sqrt(tf.math.reduce_variance(h))
        mean = tf.reduce_mean(h)
        return self.strength * (8*var+ 0.0002*mean)
        #return self.strength * tf.reduce_mean(entropy_per_output)

    def get_config(self):
        return {
            "mean_vector": self.mean_vector.numpy().tolist(),
            "strength": float(self.strength.numpy()),
            "epsilon": self.epsilon,
            "temperature": self.temperature,
        }