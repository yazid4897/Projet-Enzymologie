import numpy as np

from sklearn.ensemble import ExtraTreesRegressor
from sklearn.metrics import (
    r2_score,
    mean_squared_error,
    mean_absolute_error
)

# Charger le dataset
data = np.load(
    "Dataset_ExtraTrees_58_variables_REENVOI.npz",
    allow_pickle=True
)

X_train = data["X_train"]
X_test = data["X_test"]

y_train = data["y_train"]
y_test = data["y_test"]

# Créer le modèle
model = ExtraTreesRegressor(
    n_estimators=150,
    max_depth=None,
    min_samples_split=2,
    min_samples_leaf=2,
    max_features=0.5,
    random_state=40,
    n_jobs=-1
)

# Entraîner Extra Trees
model.fit(X_train, y_train)

# Prédire les activités du jeu de test
y_pred = model.predict(X_test)

# Calculer les métriques
r2 = r2_score(y_test, y_pred)
mse = mean_squared_error(y_test, y_pred)
rmse = np.sqrt(mse)
mae = mean_absolute_error(y_test, y_pred)

print("R² :", r2)
print("MSE :", mse)
print("RMSE :", rmse)
print("MAE :", mae)