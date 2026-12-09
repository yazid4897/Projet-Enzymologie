#Imports

from sklearn.metrics import (
    mean_squared_error,
    mean_absolute_error,
    r2_score
)
from scipy.stats import spearmanr
import numpy as np
import numpy as np
import matplotlib.pyplot as plt
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_squared_error, r2_score
from sklearn.model_selection import GridSearchCV

#Data set
data = np.load("./Enzymologie_startngo/Data_set_vectorisé/matrices_ml_M3_SMILES_bradford_60_40.npz")

X_train = data["X_train"]
X_test = data["X_test"]

y_train = data["y_train"]
y_test = data["y_test"]

# Données de Q5N2G0, à prédire ensuite
X_prediction = data["X_prediction"]

# modèle d'apprentissage
# Hyperparameters tuning result : {'n_estimators': 200, 'min_samples_split': 2, 'min_samples_leaf': 1, 'max_features': 0.5, 'max_depth': None}
model = RandomForestRegressor(
    n_estimators=200,
    max_depth=None,
    random_state=40,
    min_samples_split=2,
    min_samples_leaf=1,
    max_features=0.5
)

# Train the model
model.fit(X_train, y_train)

# Predict numerical values
y_pred = model.predict(X_test)

# Métriques
mse = mean_squared_error(y_test, y_pred)
rmse = np.sqrt(mse)
mae = mean_absolute_error(y_test, y_pred)
r2 = r2_score(y_test, y_pred)
spearman, p_value = spearmanr(y_test, y_pred)

print(f"MSE : {mse:.4f}")
print(f"RMSE : {rmse:.4f}")
print(f"MAE : {mae:.4f}")
print(f"R² : {r2:.4f}")
print(f"Spearman : {spearman:.4f}")


